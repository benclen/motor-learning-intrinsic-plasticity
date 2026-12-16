"""Core simulation machinery for the SDTC model (PENA fibre, PyFibers + NEURON).

Every experiment shares this module so they cannot silently diverge. It owns waveform loading + grid-alignment, fibre
construction, the numerical guards, the threshold search (returning V/m plus
diagnostics) and the S-D curve driver.

Units: with ``fiber.potentials = coordinates[:, 2] * 1e-3`` a ``stimamp`` of 1
is exactly 1 V/m. All thresholds are therefore in
V/m, reported as ``abs(stimamp)``.
"""

from __future__ import annotations

import warnings
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import scipy.io as sio
from neuron import h
from scipy.interpolate import interp1d

from pyfibers import FiberModel, ScaledStim, build_fiber

from .config import SimConfig
from .paths import WAVEFORM_PATH
from .sdtc_fitting import est_time_constant

# The measured cTMS waveform record is read from data/resources/ctms_wvfrm_2025.mat,
# the same file the TMS analysis uses (see paths.py).

# The warning PyFibers' ap_checker emits when APs are detected at other locations
# than expected; counted per threshold search as a diagnostic.
_PROPAGATION_WARN_SUBSTR = "APs detected at locations other than"


# ---------------------------------------------------------------------------
# Waveform loading + grid alignment
# ---------------------------------------------------------------------------

def load_ctms_waveforms(mat_file=WAVEFORM_PATH):
    """Load the measured cTMS waveform record.

    :return: (waveforms [n_samples x n_pw], pulse_widths [µs], t_ms, fs [Hz]).
    """
    mat = sio.loadmat(str(mat_file), squeeze_me=False)
    ctms = mat["ctms_wvfrm"][0, 0]
    waveforms = np.array(ctms["wvfrm"], dtype=np.float64)
    pulse_widths = np.array(ctms["pw"], dtype=np.float64).flatten()
    fs = float(ctms["fs"].flatten()[0])
    t_ms = np.arange(waveforms.shape[0]) / fs * 1e3
    return waveforms, pulse_widths, t_ms, fs


def assert_grid_aligned(cfg: SimConfig, sample_interval_ms: float) -> None:
    """Guard: ``pulse_start/dt`` integral, and ``dt`` commensurate with the record grid.

    The waveform record is point-sampled on the simulation grid, and the SDTC fit
    runs against the full 2 MHz record; the two must see a consistent waveform. ``fs`` is not exactly 2e6 so ratios like
    ``dt/sample_interval`` for ``dt = 0.0005`` evaluate to 0.9999999999999998 —
    hence a tolerance, not ``is_integer()``.

    Commensurability, not strict ``dt/sample_interval`` integrality, because a finer
    dt must be allowed (check_regression's dt table uses 0.00025 ms, ratio 0.5). The
    rule's intent is to avoid aliasing, which only arises when dt is *coarser* than the record and
    decimation misses the peak. When dt is finer, linear ``interp1d`` fills the
    midpoints and the record grid is a subset of the sim grid — physically sound.
    So the correct condition is that one of {dt, sample_interval} is an integer
    multiple of the other. This still rejects genuinely misaligned dt (e.g. 0.0003).
    """
    def _integral(x: float) -> bool:
        return abs(x - round(x)) < 1e-6

    ratio_pulse = cfg.pulse_start / cfg.dt
    if not _integral(ratio_pulse):
        raise ValueError(
            f"pulse_start ({cfg.pulse_start} ms) is not an integer multiple of dt "
            f"({cfg.dt} ms): ratio = {ratio_pulse}."
        )

    ratio_grid = cfg.dt / sample_interval_ms
    if not (_integral(ratio_grid) or _integral(1.0 / ratio_grid)):
        raise ValueError(
            f"dt ({cfg.dt} ms) is not commensurate with the waveform sample interval "
            f"({sample_interval_ms} ms): dt/interval = {ratio_grid}, neither it nor "
            "its reciprocal is integral."
        )


def build_waveform_funcs(waveforms, pulse_widths, t_ms, cfg: SimConfig):
    """Build interpolated waveform callables, one per target pulse width.

    Verifies grid alignment first (raises ``ValueError`` otherwise), then returns
    ``(funcs, wvfrm_cols)`` keyed by pulse width. ``funcs[pw](t_ms)`` gives the
    normalised waveform value; ``wvfrm_cols[pw]`` is the raw record column used
    by the SDTC fit.
    """
    sample_interval_ms = float(t_ms[1] - t_ms[0])
    assert_grid_aligned(cfg, sample_interval_ms)

    funcs = {}
    wvfrm_cols = {}
    for target_pw in cfg.target_pws_us:
        idx = int(np.argmin(np.abs(pulse_widths - target_pw)))
        wvfrm_col = waveforms[:, idx]
        t_shifted = t_ms + cfg.pulse_start
        func = interp1d(t_shifted, wvfrm_col, kind="linear",
                        bounds_error=False, fill_value=(0, 0))
        funcs[target_pw] = func
        wvfrm_cols[target_pw] = wvfrm_col
    return funcs, wvfrm_cols


# ---------------------------------------------------------------------------
# Fibre construction
# ---------------------------------------------------------------------------

def build_axon_fiber(cfg: SimConfig):
    """Build a fibre (``cfg.fiber_model``, PENA by default) and install the uniform-field potentials.

    ``fiber.potentials = coordinates[:, 2] * 1e-3`` makes ``stimamp`` a field
    strength in V/m. ``fiber.coordinates`` has one row per section; ``fiber[i]``
    indexes nodes and ``fiber.apc[i]`` is the APCount for node ``i``.
    """
    fiber = build_fiber(
        FiberModel[cfg.fiber_model],
        diameter=cfg.diameter,
        n_nodes=cfg.n_nodes,
        passive_end_nodes=cfg.passive_end_nodes,
        temperature=cfg.temperature,
    )
    fiber.potentials = fiber.coordinates[:, 2] * 1e-3
    return fiber


# ---------------------------------------------------------------------------
# Guards
# ---------------------------------------------------------------------------

def assert_integrator_ok() -> None:
    """Raise if NEURON is not on backward Euler.

    ``h.secondorder`` is a NEURON *global* that persists across fibre builds
    within a process. Crank-Nicolson (``secondorder == 2``) silently drops
    thresholds ~30x on the staircase extracellular drive. Backward Euler is the physical branch.
    """
    if h.secondorder != 0:
        raise RuntimeError(
            f"h.secondorder == {h.secondorder}, expected 0 (backward Euler). "
            "Crank-Nicolson rings on the staircase extracellular drive and drops "
            "thresholds ~30x."
        )


# ---------------------------------------------------------------------------
# Settled resting potential
# ---------------------------------------------------------------------------

def measure_settled_vm(fiber, cfg: SimConfig) -> float:
    """Measure and validate the equilibrated node Vm at t=0.

    Builds a throwaway ``ScaledStim`` with the cfg's timing and calls
    ``pre_run_setup``, which runs the ``t_init_ss -> 0`` steady-state period and
    asserts stability. Returns the centre node's Vm (MRG 10 µm reference: −79.960142 mV,
    checked by experiments/check_regression.py).

    Note this uses PyFibers' ``_steady_state`` guard, which raises when the settled
    Vm is >1 mV from ``fiber.v_rest``. A stable-but-depolarised condition (e.g. gNaT
    1.32×) trips it even though its rest is perfectly stable. Prefer
    :func:`align_v_rest_and_check` on modified fibres — it aligns ``v_rest`` first.
    """
    with warnings.catch_warnings():
        # zero waveform trips the "max abs value 1" recommendation warning
        warnings.simplefilter("ignore")
        stim = ScaledStim(
            waveform=lambda t: 0.0,
            dt=cfg.dt,
            tstop=cfg.tstop,
            t_init_ss=cfg.t_init_ss,
            dt_init_ss=cfg.dt_init_ss,
        )
        stim.pre_run_setup(fiber)
    return fiber[len(fiber) // 2](0.5).v


@dataclass
class StabilityResult:
    """Resting-state alignment + stability diagnostics for one fibre."""

    settled_vm_mV: float        # guard-free settled centre Vm
    drift_mV: float             # centre-node drift over the stability window
    vmax_mV: float              # max centre Vm during the stability window
    n_spont_aps: int            # upward crossings of ap_thresh at centre (spontaneous)
    stable: bool                # within drift tol and no spontaneous APs
    runaway: bool               # not stable (no physiological rest)


def align_v_rest_and_check(fiber, cfg: SimConfig, *, settle_extra_ms=5.0,
                           drift_tol_mV=0.5, ap_thresh_mV=-20.0,
                           raise_on_runaway=True) -> StabilityResult:
    """Align ``fiber.v_rest`` to the true settled Vm and check resting stability.

    Applies to **every** condition, not just depol (a conductance change can shift
    the resting potential > 1 mV — gNaT does — and PyFibers' ``_steady_state`` guard
    then refuses a perfectly stable but depolarised rest). It replaces that guard with
    an explicit procedure while reusing PyFibers' *own* settle, so the settled Vm is
    bit-identical to the initial condition each threshold-search simulation starts from:

    1. **Settle past the guard.** Call ``pre_run_setup`` (the ``t_init_ss -> 0`` coarse
       settle). If it raises "rest potential ... are different" the fibre settled to a
       stable but depolarised Vm; read it, set ``fiber.v_rest`` to it (PyFibers reads
       ``fiber(0.5)`` and compares with ``atol=0.01``), and retry — which now passes.
       If it raises "did not reach a stable Vm", the coarse settle was still moving:
       a runaway.
    2. **Explicit stability check.** From the settled ``t=0`` state, advance a further
       ``settle_extra_ms`` at the fine ``dt``; classify by node drift and spontaneous
       firing. This distinguishes a *stable-but-depolarised* rest (drift small, no
       firing — allowed) from a *runaway* (large drift and/or firing — refused).

    The extra advance perturbs ``h.t``, but every downstream ``pre_run_setup`` re-runs
    the settle from the aligned ``v_rest``, so nothing carries over. Reported per
    condition: settled node Vm, drift, spontaneous APs and ``stable``.
    """
    centre = len(fiber) // 2

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        stim = ScaledStim(
            waveform=lambda t: 0.0, dt=cfg.dt, tstop=cfg.tstop,
            t_init_ss=cfg.t_init_ss, dt_init_ss=cfg.dt_init_ss,
        )

        # --- 1. settle past the guard ------------------------------------
        coarse_runaway = False
        try:
            stim.pre_run_setup(fiber)
        except RuntimeError as e:
            if "did not reach a stable" in str(e):
                coarse_runaway = True  # last coarse step still moving > 1 mV
            # Align v_rest to PyFibers' centre reading and retry.
            fiber.v_rest = fiber(0.5).v
            try:
                stim.pre_run_setup(fiber)
            except RuntimeError:
                coarse_runaway = True

        settled = fiber[centre](0.5).v

        # --- 2. explicit stability check (fine dt) -----------------------
        # fiber.apc exists after pre_run_setup, but re-detect firing from the
        # centre-node trace so this check is self-contained.
        h.dt = cfg.dt
        n_extra = int(round(settle_extra_ms / cfg.dt))
        vmax = settled
        n_spont = 0
        prev_v = settled
        for _ in range(n_extra):
            h.fadvance()
            v = fiber[centre](0.5).v
            if v > vmax:
                vmax = v
            if prev_v <= ap_thresh_mV < v:
                n_spont += 1
            prev_v = v
        final = fiber[centre](0.5).v

    drift = final - settled
    fired = (vmax > ap_thresh_mV) or (n_spont > 0)
    stable = (abs(drift) <= drift_tol_mV) and (not fired) and (not coarse_runaway)
    runaway = not stable

    if runaway and raise_on_runaway:
        raise RuntimeError(
            f"Fibre has no stable resting state (runaway): settled {settled:.3f} mV, "
            f"drift {drift:+.4f} mV over {settle_extra_ms} ms, Vmax {vmax:.3f} mV, "
            f"{n_spont} spontaneous AP(s)"
            f"{', coarse settle unconverged' if coarse_runaway else ''}. Distinct "
            "from a stable-but-depolarised rest, which passes."
        )

    return StabilityResult(settled_vm_mV=settled, drift_mV=drift, vmax_mV=vmax,
                           n_spont_aps=n_spont, stable=stable, runaway=runaway)


# ---------------------------------------------------------------------------
# Leak-reversal shift and the achieved-Vm solver (the resting-potential sweep)
# ---------------------------------------------------------------------------

# Baseline v_rest of the unmodified fibre (PyFibers' MRG-family build default). The nominal shift d
# is applied on top of this both as the finitialize initial condition and as the
# _steady_state trip-wire.
_BASE_V_REST = -80.0

# Measured secant seed gain: achieved ΔVm / nominal shift ≈ 1.34 over ±1 mV at the
# initiation node (measured values 1.31–1.39). d0 = Δtarget / 1.34 lands within ~1%.
_SHIFT_GAIN = 1.34


def shift_leak_reversals(fiber, d: float) -> int:
    """Shift every leak reversal by ``d`` mV.

    Shifts **both** each active node's ``el_axnode_myel`` **and** every ``e_pas``
    segment (MYSA/FLUT/STIN plus the passive end nodes) by the common offset ``d``.
    This is the biophysically coherent way to depolarise the resting fibre: shifting
    only the nodal reversal (or only the internodal one) would hold the node
    depolarised by a standing axial current rather than give a new resting state.

    The shift is **incremental** — it adds ``d`` to whatever is already set — so the
    solver applies successive deltas without rebuilding, and it composes with any
    mechanism modifier already on the fibre. Returns the number
    of reversals moved.
    """
    changed = 0
    for sec in fiber.sections:
        for seg in sec:
            if hasattr(seg, "axnode_myel"):
                seg.axnode_myel.el += d
                changed += 1
            if hasattr(seg, "e_pas"):
                seg.e_pas += d
                changed += 1
    if changed == 0:
        raise RuntimeError("No leak reversals (el_axnode_myel / e_pas) found on fibre.")
    return changed


def _settle_node_vm(fiber, cfg: SimConfig, node_indices) -> dict:
    """Equilibrate the fibre and read Vm at each requested node index.

    One ``pre_run_setup`` settle (the same machinery as ``measure_settled_vm``),
    returning ``{idx: Vm_mV}``. ``fiber.v_rest`` must already be set by the caller —
    it is used as the ``finitialize`` seed.

    **Guard-tolerant, by the same argument as** :func:`align_v_rest_and_check`.
    PyFibers' ``_steady_state`` raises when the settled Vm ends up >1 mV from
    ``fiber.v_rest``. The caller's seed is only a seed: for the depol sweep the fibre
    is otherwise unmodified and rests within 1 mV of it, but when :func:`set_node_vm`
    is composed *on top of a conductance change* the mechanism has
    already moved rest — gNaP 4x, gNaT 2x and gK 0.25x all exceed 1 mV — and the guard
    fires on a perfectly stable rest. PyFibers runs the settle before checking, so the
    settled value is readable past the exception: realign ``v_rest`` to it and retry.

    A genuine runaway ("did not reach a stable Vm") is re-raised untouched, and a
    second failure after realignment propagates too — the caller records it.

    Only the *error* path changes; when the guard does not fire this is bit-identical
    to a plain ``pre_run_setup`` (verified against exp1's stored depol solver records).
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        stim = ScaledStim(
            waveform=lambda t: 0.0,
            dt=cfg.dt,
            tstop=cfg.tstop,
            t_init_ss=cfg.t_init_ss,
            dt_init_ss=cfg.dt_init_ss,
        )
        try:
            stim.pre_run_setup(fiber)
        except RuntimeError as e:
            if "did not reach a stable" in str(e):
                raise
            fiber.v_rest = fiber(0.5).v
            stim.pre_run_setup(fiber)
    return {i: fiber[i](0.5).v for i in node_indices}


def baseline_initiation_node(cfg: SimConfig, waveform_func) -> int:
    """Initiation node index from one baseline threshold search.

    The initiation node is *measured*, not hardcoded, because it moves with
    ``n_nodes`` and ``passive_end_nodes`` (for the paper's fibre it is index 23,
    i.e. node 24 of 25). Use e.g. the 30 µs waveform.
    """
    fiber = build_axon_fiber(cfg)
    res = find_threshold_Vpm(fiber, waveform_func, cfg)
    if res.initiation_node is None:
        raise RuntimeError("Baseline threshold search fired no APs; cannot locate "
                           "the initiation node.")
    return res.initiation_node


def set_node_vm(fiber, target_vm_mV=None, cfg=None, *, target_delta_mV=None,
                node="initiation", init_node=None, tol=1e-4, max_iter=8) -> dict:
    """Solve the leak-reversal shift that drives one node's settled Vm to a target.

    Secant iteration on the nominal shift ``d`` (mV), seeded with the measured gain
    1.34; each evaluation is a ~1 s settle, not a threshold search. Targets the
    initiation node by default and records the centre node alongside — the shift is
    not perfectly uniform along the cable (~3.4% end-vs-centre at +1 mV) and
    threshold is set at the end.

    Give **either** an absolute ``target_vm_mV`` **or** a ``target_delta_mV`` relative
    to the fibre's own unshifted (d=0) settle. The delta form is what the depol sweep
    uses — it makes a condition self-contained (just a ΔVm), so nothing needs the
    baseline Vm pre-resolved, and it composes with a mechanism modifier already on the
    fibre (target_delta = 0 then restores the perturbed rest to baseline).

    :param node: ``"initiation"`` (needs ``init_node``), ``"centre"``, or an int index.
    :param init_node: initiation node index (from :func:`baseline_initiation_node`),
        required when ``node == "initiation"``.
    :param tol: convergence tolerance on achieved Vm, in mV.
    :returns: ``{nominal_shift_mV, achieved_vm_mV, achieved_vm_centre_mV,
        achieved_delta_mV, base_vm_mV, target_vm_mV, target_node, centre_node,
        n_iter, converged}``. ``achieved_delta_mV`` and ``base_vm_mV`` are relative to
        the fibre's own d=0 settle. ``converged`` is reported honestly — the caller
        decides on ``False``.
    """
    if cfg is None:
        raise ValueError("set_node_vm requires cfg.")
    if (target_vm_mV is None) == (target_delta_mV is None):
        raise ValueError("Give exactly one of target_vm_mV or target_delta_mV.")

    centre_idx = len(fiber) // 2
    if node == "centre":
        idx = centre_idx
    elif node == "initiation":
        if init_node is None:
            raise ValueError("set_node_vm(node='initiation') requires init_node "
                             "(resolve it once via baseline_initiation_node).")
        idx = int(init_node)
    elif isinstance(node, (int, np.integer)):
        idx = int(node)
    else:
        raise ValueError(f"node must be 'initiation', 'centre', or an int, got {node!r}.")

    applied = 0.0  # cumulative shift currently on the fibre

    def settle(d):
        nonlocal applied
        shift_leak_reversals(fiber, d - applied)
        applied = d
        fiber.v_rest = _BASE_V_REST + d
        vm = _settle_node_vm(fiber, cfg, {idx, centre_idx})
        return vm[idx], vm[centre_idx]

    # Point A: the free d=0 settle fixes the baseline (and, for the delta form, the
    # absolute target that everything below solves against).
    vm0, vc0 = settle(0.0)
    base_vm = vm0
    if target_delta_mV is not None:
        target_vm_mV = base_vm + target_delta_mV
    err0 = vm0 - target_vm_mV
    best = {"d": 0.0, "vm": vm0, "vc": vc0, "err": err0}
    n_iter = 0
    converged = abs(err0) <= tol

    if not converged:
        # Point B: gain-seeded step.
        d1 = (target_vm_mV - vm0) / _SHIFT_GAIN
        d_prev, err_prev = 0.0, err0
        d_cur = d1
        for n_iter in range(1, max_iter + 1):
            vm, vc = settle(d_cur)
            err = vm - target_vm_mV
            if abs(err) < abs(best["err"]):
                best = {"d": d_cur, "vm": vm, "vc": vc, "err": err}
            if abs(err) <= tol:
                converged = True
                break
            denom = err - err_prev
            if denom == 0.0:
                break  # flat secant; bail with best-so-far
            d_next = d_cur - err * (d_cur - d_prev) / denom
            d_prev, err_prev = d_cur, err
            d_cur = d_next

    # Leave the fibre in the state matching the reported best point — the caller
    # runs a threshold search on it next, and on non-convergence the last settled
    # shift need not be the best one.
    if applied != best["d"]:
        settle(best["d"])

    return {
        "nominal_shift_mV": best["d"],
        "achieved_vm_mV": best["vm"],
        "achieved_vm_centre_mV": best["vc"],
        "achieved_delta_mV": best["vm"] - base_vm,
        "base_vm_mV": base_vm,
        "target_vm_mV": target_vm_mV,
        "target_node": idx,
        "centre_node": centre_idx,
        "n_iter": n_iter,
        "converged": converged,
    }


# ---------------------------------------------------------------------------
# Threshold search
# ---------------------------------------------------------------------------

@dataclass
class ThresholdResult:
    """One threshold search plus its diagnostics."""

    threshold_Vpm: float
    n_aps: int
    ap_time_ms: float | None
    initiation_node: int | None
    settled_vm_mV: float
    drift_mV: float
    stable: bool
    n_sims: int
    n_propagation_warnings: int


def _initiation_node(fiber) -> int | None:
    """Node index with the earliest AP time among nodes that fired, else None."""
    best_node = None
    best_time = None
    for i, apc in enumerate(fiber.apc):
        if apc.n > 0:
            t = apc.time
            if best_time is None or t < best_time:
                best_time = t
                best_node = i
    return best_node


def find_threshold_Vpm(fiber, waveform_func, cfg: SimConfig) -> ThresholdResult:
    """Bisection threshold search returning V/m plus diagnostics.

    Enforces backward Euler, validates that the stimamp bounds actually bracket
    (loud failure instead of PyFibers' silent bound expansion), instruments the
    propagation warnings, and records the initiation node from ``fiber.apc``.
    """
    assert_integrator_ok()

    # Align v_rest to the true settled Vm and classify resting stability BEFORE the
    # search — a conductance change (gNaT especially) can shift rest > 1 mV and trip
    # PyFibers' guard on an otherwise stable rest. Raises loudly on a genuine runaway.
    stab = align_v_rest_and_check(fiber, cfg)
    settled_vm = stab.settled_vm_mV

    stim = ScaledStim(
        waveform=waveform_func,
        dt=cfg.dt,
        tstop=cfg.tstop,
        t_init_ss=cfg.t_init_ss,
        dt_init_ss=cfg.dt_init_ss,
    )

    # Count every simulation the search runs (bracket check + bisection + final
    # validation) by shadowing the bound method with a counting wrapper.
    _n_sims = {"n": 0}
    _orig_run_sim = stim.run_sim

    def _counting_run_sim(*args, **kwargs):
        _n_sims["n"] += 1
        return _orig_run_sim(*args, **kwargs)

    stim.run_sim = _counting_run_sim

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")

        # --- Bracket validation (replaces PyFibers' silent expansion) --------
        # Bounds that do not bracket are reported, not silently widened (widening
        # costs many wasted full-length simulations).
        supra_top, (ntop, _) = stim.threshsim(
            cfg.stimamp_top, fiber, ap_detect_location=cfg.ap_detect_location)
        supra_bot, (nbot, _) = stim.threshsim(
            cfg.stimamp_bottom, fiber, ap_detect_location=cfg.ap_detect_location)
        if not supra_top or supra_bot:
            raise RuntimeError(
                "stimamp bounds do not bracket the threshold. "
                f"stimamp_top={cfg.stimamp_top} V/m -> {'supra' if supra_top else 'sub'}"
                f"-threshold ({ntop} APs); "
                f"stimamp_bottom={cfg.stimamp_bottom} V/m -> "
                f"{'supra' if supra_bot else 'sub'}-threshold ({nbot} APs). "
                "Widen the bounds in SimConfig (never let them expand silently)."
            )

        # --- Bisection search -----------------------------------------------
        threshold_amp, (n_aps, ap_time) = stim.find_threshold(
            fiber,
            stimamp_top=cfg.stimamp_top,
            stimamp_bottom=cfg.stimamp_bottom,
            termination_mode=cfg.termination_mode,
            termination_tolerance=cfg.termination_tolerance,
            ap_detect_location=cfg.ap_detect_location,
            fail_on_end_excitation=None,
        )

        n_prop = sum(
            1 for w in caught if _PROPAGATION_WARN_SUBSTR in str(w.message)
        )

    stim.run_sim = _orig_run_sim  # restore (defensive; stim is local anyway)

    return ThresholdResult(
        threshold_Vpm=abs(threshold_amp),
        n_aps=int(n_aps),
        ap_time_ms=ap_time,
        initiation_node=_initiation_node(fiber),
        settled_vm_mV=settled_vm,
        drift_mV=stab.drift_mV,
        stable=stab.stable,
        n_sims=_n_sims["n"],
        n_propagation_warnings=n_prop,
    )


# ---------------------------------------------------------------------------
# S-D curve
# ---------------------------------------------------------------------------

def run_sd_curve(cfg: SimConfig, waveform_funcs, wvfrm_cols, fs, modifier_fn=None) -> dict:
    """Run a full strength-duration curve (all target pulse widths) for one condition.

    Rebuilds the fibre fresh for each pulse width (avoids NEURON state carry-over),
    applies ``modifier_fn(fiber)`` if given, finds the threshold in V/m, then fits
    SDTC and rheobase against the full 2 MHz record (independent of ``cfg.dt`` —
    the waveform matrix is not decimated).
    """
    pws = list(cfg.target_pws_us)
    thresholds = []
    initiation_nodes = []
    n_sims = []
    n_prop_warnings = []
    settled_vm = None
    modifier_info = None

    for k, pw in enumerate(pws):
        fiber = build_axon_fiber(cfg)
        info = modifier_fn(fiber) if modifier_fn is not None else None
        res = find_threshold_Vpm(fiber, waveform_funcs[pw], cfg)
        thresholds.append(res.threshold_Vpm)
        initiation_nodes.append(res.initiation_node)
        n_sims.append(res.n_sims)
        n_prop_warnings.append(res.n_propagation_warnings)
        if k == 0:
            settled_vm = res.settled_vm_mV
            modifier_info = info  # e.g. the set_node_vm solver block for depol

    wvfrm_matrix = np.column_stack([wvfrm_cols[pw] for pw in pws])

    tau_us, rheobase, cost = est_time_constant(
        thresholds=thresholds,
        fs=fs,
        waveforms=wvfrm_matrix,
        tau_m0=200e-6,
        mt_b0=float(np.min(thresholds)),
        mt_b_lb=0.001,
    )

    return {
        "sd_curve": {
            "pulse_widths_us": pws,
            "thresholds_Vpm": thresholds,
        },
        "sdtc_us": tau_us,
        "rheobase_Vpm": rheobase,
        "fit_cost": cost,
        "settled_vm_mV": settled_vm,
        "initiation_nodes": initiation_nodes,
        "n_sims": n_sims,
        "n_propagation_warnings": n_prop_warnings,
        "modifier_info": modifier_info,
        "config": asdict(cfg),
    }
