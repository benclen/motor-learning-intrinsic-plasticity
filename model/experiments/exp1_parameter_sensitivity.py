"""Experiment 1: parameter sensitivity of the PENA axon model.

Paper items: Fig 5a–e (the five sweeps), and the Methods paragraph "Parameter sensitivity
analyses" (ranges, 11 points, resting-stability criterion, Vm solved to 1e-4 mV).
Also supplies the brackets that exp2_fingerprint.py (Fig 5f) starts from.

Inputs:  data/resources/ctms_wvfrm_2025.mat (via axon_sdtc.paths)
Outputs: results/model/exp1_sensitivity_d3.66_dt0.5us/<sweep>/<condition>/experiment_results.json
Run time: about 1.5–2 h on 6 workers (laptop; longer if it throttles).

Five sweeps, **11 points each with baseline exactly at the centre**. Each sweep has its
OWN range, chosen so the mechanisms produce comparable ΔSDTC excursions (~±10%) rather
than sharing one factor axis — see the ``_COND_FACTORS`` comment block for the rationale
and the measured spans:

  nap             0.25–4.0×, log-spaced (ratio 2^0.4), 1.000 dead centre.
  nat             0.85–1.15×, linear 0.03 (±15% of baseline gNaT).
  k               0.5–2.0×, log-spaced (ratio 2^0.2), 1.000 dead centre.
  depol           ±1.0 mV **achieved** ΔVm at the initiation node, linear 0.2 mV.
                  Each condition solves the leak-reversal shift for its target
                  via ``axon_sdtc.set_node_vm`` and records the achieved value, the
                  centre-node value, the nominal shift and ``converged``.
  diameter        0.5–1.5× base *axon* diameter (axon 1–3 µm = fibre 1.85–5.47 µm at
                  the 3.66 µm baseline), linear.

Machinery (waveform, fibre, threshold search, SDTC fit) lives in ``axon_sdtc``.
Execution is parallel at **(condition, pulse width)** granularity — 55 conditions ×
4 pulse widths = 220 independent tasks — via ``ProcessPoolExecutor`` (default 6
workers). The SDTC fit stays in the *parent*: workers return thresholds, the parent
assembles the four per condition and calls ``est_time_constant`` once. Each
condition's JSON is written as it completes and existing conditions are skipped on
startup, so the run is safe to interrupt and restart.

Usage (from model/):
  .venv/Scripts/python.exe experiments/exp1_parameter_sensitivity.py    # production (dt 0.5 µs)
  .venv/Scripts/python.exe experiments/exp1_parameter_sensitivity.py --sweep depol
  .venv/Scripts/python.exe experiments/exp1_parameter_sensitivity.py --dt 0.001   # dev only

Figures are produced separately by experiments/plot_panels.py (the single figure
entry point), which reads the JSON this script writes.
"""

import sys
import json
import argparse
from pathlib import Path
from dataclasses import replace, asdict
from datetime import datetime
from concurrent.futures import ProcessPoolExecutor, as_completed

# Force UTF-8 stdout so µ / → / Δ don't crash on Windows cp1252 consoles / redirects.
try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

import numpy as np

# Editable install exposes ``axon_sdtc``; keep a sys.path fallback for safety.
try:
    from axon_sdtc import (
        SimConfig, WAVEFORM_PATH,
        baseline_initiation_node, build_axon_fiber, build_waveform_funcs,
        est_time_constant, find_threshold_Vpm, load_ctms_waveforms,
        results_dir, set_node_vm,
    )
    from axon_sdtc.config import (
        axon_diameter, fibre_diameter_for_axon, validate_diameter)
except ModuleNotFoundError:  # pragma: no cover - fallback if not pip-installed
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from axon_sdtc import (
        SimConfig, WAVEFORM_PATH,
        baseline_initiation_node, build_axon_fiber, build_waveform_funcs,
        est_time_constant, find_threshold_Vpm, load_ctms_waveforms,
        results_dir, set_node_vm,
    )
    from axon_sdtc.config import (
        axon_diameter, fibre_diameter_for_axon, validate_diameter)

PW_ORDER = (30, 60, 90, 120)


# -----------------------------------------------------------------------
# Fibre parameter modifiers (operate on a fibre from the core)
# -----------------------------------------------------------------------

def _scale_axnode(fiber, attr, scale):
    changed = 0
    for sec in fiber.sections:
        for seg in sec:
            if hasattr(seg, "axnode_myel"):
                setattr(seg.axnode_myel, attr, getattr(seg.axnode_myel, attr) * scale)
                changed += 1
    if changed == 0:
        raise RuntimeError("No axnode_myel mechanisms found.")


def scale_gnapbar(fiber, scale):
    """Scale persistent Na conductance on all axnode_myel segments."""
    _scale_axnode(fiber, "gnapbar", scale)


def scale_gnabar(fiber, scale):
    """Scale transient Na conductance on all axnode_myel segments."""
    _scale_axnode(fiber, "gnabar", scale)


def scale_gkbar(fiber, scale):
    """Scale slow K conductance on all axnode_myel segments."""
    _scale_axnode(fiber, "gkbar", scale)


# Depolarisation (the Vm sweep) is not a modifier here: it is the leak-reversal
# solver ``axon_sdtc.set_node_vm``, applied in ``_apply_modifier`` below.

_SCALE_FN = {"nap": scale_gnapbar, "nat": scale_gnabar, "k": scale_gkbar}


# -----------------------------------------------------------------------
# Sweep definitions
# -----------------------------------------------------------------------

# Every sweep uses the SAME number of points with the baseline dead centre, but its
# OWN range. A shared factor axis would not be a neutral comparison, because the
# mechanisms' absolute conductances differ by orders of magnitude (PENA gnabar 2.333 vs
# gnapbar 0.010 S/cm², a 233:1 ratio — so nat 1→2× adds 2.33 S/cm² while nap 1→4× adds
# only 0.03). Instead each range is chosen to produce a comparable ΔSDTC excursion
# (~±10%), so the four membrane panels can share y-limits and the reader is pointed at
# the very different x-spans. Ranges and the ΔSDTC / ΔRh they span (3.66 µm fibre):
#     nap    0.25–4.0×      ΔSDTC  -1.7 .. +8.4%    ΔRh  +2.0 .. -9.2%
#     nat    0.85–1.15×     ΔSDTC  -9.1 .. +10.8%   ΔRh +16.0 .. -13.9%
#     k      0.5–2.0×       ΔSDTC  +8.4 .. -10.0%   ΔRh  -9.4 .. +13.9%
#     depol  ±1.0 mV        ΔSDTC -10.0 .. +12.5%   ΔRh +13.7 .. -13.2%
#     diam   axon 1–3 µm    ΔSDTC -24.6 .. +11.5%   ΔRh +225.8 .. -44.8%   (own y-axis)
# Diameter deliberately keeps its wide range and its own y-limits: the gulf between its
# modest ΔSDTC and its huge ΔRh is itself a result, not a plotting nuisance.
#
# nap/k are ratio-symmetric ranges and are LOG-spaced, which is what makes "four-fold
# down, four-fold up" true and puts 1.000 dead centre; a linear grid over 0.25–4.0×
# would put the baseline 3rd from the left. nat/depol/diameter are linear.
_N_SWEEP_POINTS = 11

_NAP_FACTORS = np.geomspace(0.25, 4.0, _N_SWEEP_POINTS)   # ratio 2^0.4, 1.000 centre
_NAT_FACTORS = np.linspace(0.85, 1.15, _N_SWEEP_POINTS)   # step 0.03, 1.000 centre
_K_FACTORS = np.geomspace(0.5, 2.0, _N_SWEEP_POINTS)      # ratio 2^0.2, 1.000 centre
_COND_FACTORS = {"nap": _NAP_FACTORS, "nat": _NAT_FACTORS, "k": _K_FACTORS}

_DEPOL_DELTAS = np.linspace(-1.0, 1.0, _N_SWEEP_POINTS)   # achieved ΔVm, 0.0 centre

# Diameter sweep, defined in *internodal axon* diameter (inside the myelin) rather than
# fibre diameter: 0.5–1.5x the baseline axon diameter — axon 1.0–3.0 µm at the 3.66 µm
# fibre baseline (axon 2.0 µm), i.e. fibre 1.85–5.47 µm — matching the 1–3 µm calibre of
# myelinated intracortical collaterals (Massimini et al. 2026, Physiol Rev), which is an
# axon, not a fibre, diameter. Conditions are still *built* (and labelled) by fibre
# diameter; each records its axon diameter for plotting.
_DIAMETER_AXON_SPAN = (0.5, 1.5)

# gNaT (nat) resting-stability boundary, measured for PENA during model development
# (dt = 1 µs, 2 µm fibre): 0.500–1.741× all keep a stable resting state; only 2.000×
# runs away (drift +0.70 mV). It sits far above the 1.15× top of the nat range, so no
# grid point is affected; it is printed with the nat table as context.
_NAT_INSTABILITY = {
    "boundary_x": 2.000,                     # the single unstable point
    "note": "no stable rest at 2.00× (runaway)",
}


def _diameter_grid(base_cfg):
    """Linear diameter grid, baseline dead centre.

    Returns *fibre* diameters. The grid is linear in internodal axon diameter
    (``_DIAMETER_AXON_SPAN``) and mapped back to fibre diameter; the centre point is
    the baseline fibre diameter itself (to float precision).
    """
    model = base_cfg.fiber_model
    lo_frac, hi_frac = _DIAMETER_AXON_SPAN
    base_a = axon_diameter(model, base_cfg.diameter)
    axons = np.linspace(base_a * lo_frac, base_a * hi_frac, _N_SWEEP_POINTS)
    fibres = np.array([fibre_diameter_for_axon(model, a) for a in axons])
    fibres[_N_SWEEP_POINTS // 2] = base_cfg.diameter  # exact baseline, label match
    return fibres


def _conductance_conditions(mech, short):
    """Scale conditions on this mechanism's own grid (``_COND_FACTORS``).

    The 1.000× point is the baseline (fn=None) and is dead centre on every grid.
    """
    conds = []
    for f in _COND_FACTORS[mech]:
        is_base = abs(f - 1.0) < 1e-9
        conds.append({
            "label": f"{short}_{f:.3f}x",
            "kind": "scale" if not is_base else "baseline",
            "mech": mech,
            "factor": float(f),
            "sweep_x": float(f),
        })
    return conds


def get_sweeps(base_cfg) -> dict:
    """Build the five-sweep definition dict for a given base config.

    Only the **diameter** sweep depends on the base config: its grid follows
    ``base_cfg.diameter`` (:func:`_diameter_grid`) and so does its ``baseline_label``.
    The three conductance grids and the depol grid are *relative*.
    """
    nat_cfg = _NAT_INSTABILITY
    diameters = _diameter_grid(base_cfg)
    base_d = base_cfg.diameter

    sweeps = {
        "nap": {
            "title": "Persistent Na+ (gNaP)", "color": "#D32F2F", "short": "NaP",
            "x_label": "gNaP (× baseline)", "x_log": True,
            "baseline_label": "NaP_1.000x", "baseline_x": 1.0,
            "conditions": _conductance_conditions("nap", "NaP"),
        },
        "nat": {
            "title": "Transient Na+ (gNaT)", "color": "#1976D2", "short": "NaT",
            # Linear ±15% range, so a linear x-axis.
            "x_label": "gNaT (× baseline)", "x_log": False,
            "baseline_label": "NaT_1.000x", "baseline_x": 1.0,
            "conditions": _conductance_conditions("nat", "NaT"),
            "instability_boundary_x": nat_cfg["boundary_x"],
            "instability_note": nat_cfg["note"],
        },
        "k": {
            "title": "Potassium (gK)", "color": "#388E3C", "short": "K",
            "x_label": "gK (× baseline)", "x_log": True,
            "baseline_label": "K_1.000x", "baseline_x": 1.0,
            "conditions": _conductance_conditions("k", "K"),
        },
        "depol": {
            "title": "Resting potential (Vm)", "color": "#F57C00", "short": "Vm",
            "x_label": "achieved ΔVm (mV)", "x_log": False,
            "baseline_label": "dVm_+0.0", "baseline_x": 0.0,
            "conditions": [
                {"label": f"dVm_{d:+.1f}",
                 "kind": "depol" if abs(d) > 1e-9 else "baseline",
                 "delta": float(d), "sweep_x": float(d)}
                for d in _DEPOL_DELTAS
            ],
        },
        "diameter": {
            "title": "Axon diameter", "color": "#7B1FA2", "short": "Diam",
            "x_label": "diameter (µm)", "x_log": False,
            "baseline_label": f"d_{base_d:g}um", "baseline_x": float(base_d),
            "conditions": [
                {"label": f"d_{d:g}um", "kind": "diameter",
                 "diameter": float(d), "sweep_x": float(d)}
                for d in diameters
            ],
        },
    }
    return sweeps


# Module-level SWEEPS for the default config (3.66 µm). main() rebuilds it with
# get_sweeps(base_cfg) in case --diameter is changed, and exp2 rebinds it the same way.
SWEEPS = get_sweeps(SimConfig())


def condition_cfg(base_cfg, cond):
    """Config for one condition — only the diameter sweep changes the geometry."""
    if cond.get("kind") == "diameter":
        return replace(base_cfg, diameter=cond["diameter"])
    return base_cfg


# -----------------------------------------------------------------------
# Worker (runs in a spawned process; args must be picklable)
# -----------------------------------------------------------------------

_WF = None  # per-worker cache: (waveforms, pulse_widths, t_ms, fs)


def _init_worker(waveform_path):
    global _WF
    _WF = load_ctms_waveforms(waveform_path)


def _apply_modifier(fiber, cfg, cond, init_node):
    """Apply a condition's modifier to a freshly built fibre; return its info dict."""
    kind = cond.get("kind")
    if kind == "scale":
        _SCALE_FN[cond["mech"]](fiber, cond["factor"])
        return None
    if kind == "depol":
        return set_node_vm(fiber, cfg=cfg, target_delta_mV=cond["delta"],
                           node="initiation", init_node=init_node)
    # "baseline" and "diameter" need no modifier (diameter is baked into cfg).
    return None


def run_task(task):
    """One (condition, pulse-width) threshold search. Runs in a worker process."""
    cond = task["cond"]
    cfg = task["cfg"]
    pw = task["pw"]
    init_node = task["init_node"]

    waveforms, pulse_widths, t_ms, fs = _WF
    single = replace(cfg, target_pws_us=(pw,))
    funcs, _cols = build_waveform_funcs(waveforms, pulse_widths, t_ms, single)

    fiber = build_axon_fiber(cfg)
    info = _apply_modifier(fiber, cfg, cond, init_node)
    res = find_threshold_Vpm(fiber, funcs[pw], cfg)

    return {
        "sweep": task["sweep"], "label": cond["label"], "pw": pw,
        "threshold_Vpm": res.threshold_Vpm,
        "initiation_node": res.initiation_node,
        "ap_time_ms": res.ap_time_ms,
        "settled_vm_mV": res.settled_vm_mV,
        "drift_mV": res.drift_mV,
        "stable": res.stable,
        "n_sims": res.n_sims,
        "n_propagation_warnings": res.n_propagation_warnings,
        "modifier_info": info,
    }


# -----------------------------------------------------------------------
# Parent-side assembly: four thresholds -> SDTC fit -> JSON
# -----------------------------------------------------------------------

def condition_json_path(results_root, sweep, label):
    return results_root / sweep / label / "experiment_results.json"


def assemble_condition(sweep, cond, cfg, pw_results, wvfrm_cols, fs):
    """Assemble one condition's four thresholds, fit SDTC/rheobase in the parent."""
    pws = list(PW_ORDER)
    by_pw = {r["pw"]: r for r in pw_results}
    thresholds = [by_pw[pw]["threshold_Vpm"] for pw in pws]

    wvfrm_matrix = np.column_stack([wvfrm_cols[pw] for pw in pws])
    tau_us, rheobase, cost = est_time_constant(
        thresholds=thresholds, fs=fs, waveforms=wvfrm_matrix,
        tau_m0=200e-6, mt_b0=float(np.min(thresholds)), mt_b_lb=0.001,
    )

    first = by_pw[pws[0]]
    return {
        "label": cond["label"],
        "sweep": sweep,
        "timestamp": datetime.now().isoformat(),
        "diameter": cfg.diameter,
        "axon_diameter": (axon_diameter(cfg.fiber_model, cfg.diameter)
                          if cfg.fiber_model in ("PENA", "MRG_INTERPOLATION") else None),
        "sweep_x": cond["sweep_x"],
        "exclude_common_axis": bool(cond.get("exclude_common_axis", False)),
        "sd_curve": {"pulse_widths_us": pws, "thresholds_Vpm": thresholds},
        "sdtc_us": tau_us,
        "rheobase_Vpm": rheobase,
        "fit_cost": cost,
        "settled_vm_mV": first["settled_vm_mV"],
        "drift_mV": [by_pw[pw]["drift_mV"] for pw in pws],
        "stable": all(by_pw[pw]["stable"] for pw in pws),
        "initiation_nodes": [by_pw[pw]["initiation_node"] for pw in pws],
        "n_sims": [by_pw[pw]["n_sims"] for pw in pws],
        "n_propagation_warnings": [by_pw[pw]["n_propagation_warnings"] for pw in pws],
        # depol solver block (achieved ΔVm, centre node, nominal shift, converged)
        "modifier_info": first["modifier_info"],
        "config": asdict(cfg),
    }


# -----------------------------------------------------------------------
# Task list construction (with resume-skip)
# -----------------------------------------------------------------------

def build_tasks(sweep_names, base_cfg, results_root, funcs30_for_initnode):
    """Return (tasks, skipped) — one task per (condition, pw) not already on disk.

    ``funcs30_for_initnode`` maps dt-cfg -> the 30 µs waveform func used to resolve
    the depol initiation node once per config.
    """
    tasks = []
    skipped = []
    init_node_cache = {}

    for sweep in sweep_names:
        for cond in SWEEPS[sweep]["conditions"]:
            if condition_json_path(results_root, sweep, cond["label"]).exists():
                skipped.append((sweep, cond["label"]))
                continue
            cfg = condition_cfg(base_cfg, cond)

            init_node = None
            if cond.get("kind") == "depol":
                key = (cfg.diameter, cfg.n_nodes, cfg.passive_end_nodes, cfg.dt)
                if key not in init_node_cache:
                    init_node_cache[key] = baseline_initiation_node(
                        cfg, funcs30_for_initnode)
                init_node = init_node_cache[key]

            for pw in PW_ORDER:
                tasks.append({
                    "sweep": sweep, "cond": cond, "cfg": cfg,
                    "pw": pw, "init_node": init_node,
                })
    return tasks, skipped


# -----------------------------------------------------------------------
# Determinism self-check
# -----------------------------------------------------------------------

def determinism_selfcheck(base_cfg, waveform_path, executor):
    """Assert a pooled threshold matches the same search run in the parent."""
    global _WF
    if _WF is None:
        _init_worker(waveform_path)
    probe = {
        "sweep": "nap",
        "cond": {"label": "NaP_1.000x", "kind": "baseline", "sweep_x": 1.0},
        "cfg": base_cfg, "pw": 30, "init_node": None,
    }
    serial = run_task(probe)["threshold_Vpm"]
    pooled = list(executor.map(run_task, [probe]))[0]["threshold_Vpm"]
    if serial != pooled:
        raise RuntimeError(
            f"Determinism check FAILED: serial {serial!r} != pooled {pooled!r}. "
            "The pool cannot be trusted; investigate before running.")
    print(f"  determinism check OK: baseline 30 µs = {serial:.6f} V/m "
          "(serial == pooled, bit-for-bit)")



# -----------------------------------------------------------------------
# Output tables (parent, from disk)
# -----------------------------------------------------------------------

def load_sweep(results_root, sweep):
    d = results_root / sweep
    out = []
    if not d.exists():
        return out
    order = [c["label"] for c in SWEEPS[sweep]["conditions"]]
    by_label = {}
    for cond_dir in d.iterdir():
        fp = cond_dir / "experiment_results.json"
        if fp.exists():
            with open(fp, encoding="utf-8") as f:
                data = json.load(f)
            by_label[data["label"]] = data
    return [by_label[l] for l in order if l in by_label]


def print_sweep_table(results, sweep):
    print(f"\n--- {sweep.upper()} sweep ---")
    baseline = next((r for r in results
                     if r["label"] == SWEEPS[sweep]["baseline_label"]), None)
    w = 12
    hdr = (f"{'Condition':<{w}} | {'30us':>8} | {'60us':>8} | {'90us':>8} | "
           f"{'120us':>8} | {'SDTC(us)':>9} | {'Rh':>8} | {'dSDTC%':>8} | "
           f"{'dRh%':>8} | {'|r|':>6}")
    print(hdr); print("-" * len(hdr))
    for r in results:
        thr = dict(zip(r["sd_curve"]["pulse_widths_us"], r["sd_curve"]["thresholds_Vpm"]))
        if baseline:
            d_sdtc = (r["sdtc_us"] - baseline["sdtc_us"]) / baseline["sdtc_us"] * 100
            d_rh = (r["rheobase_Vpm"] - baseline["rheobase_Vpm"]) / baseline["rheobase_Vpm"] * 100
        else:
            d_sdtc = d_rh = 0.0
        ratio = abs(d_sdtc / d_rh) if abs(d_rh) > 1e-9 else float("nan")
        # settled-Vm alignment: flag any condition that is not resting-stable.
        drift = r.get("drift_mV")
        drift_max = max(abs(d) for d in drift) if isinstance(drift, list) and drift else 0.0
        flag = "" if r.get("stable", True) else "  UNSTABLE"
        print(f"{r['label']:<{w}} | {thr.get(30,0):>8.4f} | {thr.get(60,0):>8.4f} | "
              f"{thr.get(90,0):>8.4f} | {thr.get(120,0):>8.4f} | {r['sdtc_us']:>9.1f} | "
              f"{r['rheobase_Vpm']:>8.4f} | {d_sdtc:>+8.2f} | {d_rh:>+8.2f} | {ratio:>6.3f}"
              f"{flag}")

    # Report the runaway boundary as context only. Nothing is dropped any more: the nat
    # range now tops out well below it, and exp2 reads the boundary to cap its expansion.
    if SWEEPS[sweep].get("instability_note"):
        top = max(c["sweep_x"] for c in SWEEPS[sweep]["conditions"])
        print(f"  [range] {SWEEPS[sweep]['instability_note']}; "
              f"this sweep tops out at {top:.3f}×, below that boundary.")

    if sweep == "depol":
        print("  depol solver (achieved ΔVm / centre / nominal shift / converged):")
        for r in results:
            info = r.get("modifier_info")
            if info:
                print(f"    {r['label']:<10} target {info['target_vm_mV']:.4f} -> "
                      f"achieved {info['achieved_vm_mV']:.4f} "
                      f"(Δ {info['achieved_delta_mV']:+.4f}, centre {info['achieved_vm_centre_mV']:.4f}, "
                      f"nom {info['nominal_shift_mV']:+.4f}, "
                      f"{'CONVERGED' if info['converged'] else 'NOT CONVERGED'})")


# SDTC fit upper bound (est_time_constant tau_m_ub = 100e-3 s). A fit that reaches
# it — or a near-zero rheobase — means the S-D curve has flattened (the fibre is at
# its excitability limit) and τ is unidentifiable, not a real SDTC. No condition in
# the paper's sweeps is degenerate; the test is kept because exp2 and plot_panels use
# it to refuse such a point rather than plot or match it silently.
_SDTC_FIT_BOUND_US = 100000.0


def is_degenerate_fit(r):
    """True when the SDTC fit is unidentifiable (bound-hit or near-zero rheobase)."""
    return (r["sdtc_us"] >= 0.9 * _SDTC_FIT_BOUND_US) or (r["rheobase_Vpm"] <= 0.02)


# -----------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="PENA parameter sensitivity (exp1)")
    parser.add_argument("--sweep", default=None,
                        help="Run only one sweep: nap / nat / k / depol / diameter")
    parser.add_argument("--diameter", type=float, default=SimConfig().diameter,
                        help="Base fibre diameter in µm (default 3.66; diameter sweep overrides)")
    parser.add_argument("--dt", type=float, default=None,
                        help="Timestep in ms (default SimConfig 0.0005; use 0.001 for dev)")
    parser.add_argument("--workers", type=int, default=6,
                        help="Parallel worker processes (default 6)")
    parser.add_argument("--outdir", default=None,
                        help="Results dir (default results/model/exp1_sensitivity_d<diameter>_dt<dt>us)")
    args = parser.parse_args()

    base_cfg = replace(SimConfig(), diameter=args.diameter)
    if args.dt is not None:
        base_cfg = replace(base_cfg, dt=args.dt)
    validate_diameter(base_cfg.fiber_model, base_cfg.diameter)

    # The diameter sweep grid depends on the base config, so the sweep set must be
    # rebuilt from base_cfg. Rebind the module global SWEEPS (every parent-side
    # function references it) before any of them run. Workers never touch SWEEPS —
    # they receive the condition dict directly.
    global SWEEPS
    SWEEPS = get_sweeps(base_cfg)

    # Development (dt=1 µs) and production (dt=0.5 µs) must never be confused, so the
    # results directory is tagged by diameter and dt.
    if args.outdir:
        results_root = Path(args.outdir)
    else:
        results_root = results_dir(base_cfg, "exp1_sensitivity")
    sweep_names = [args.sweep] if args.sweep else list(SWEEPS.keys())
    if args.sweep and args.sweep not in SWEEPS:
        parser.error(f"Unknown sweep '{args.sweep}'. Choose from: {', '.join(SWEEPS)}")

    # Figures are produced by experiments/plot_panels.py, which reads the JSON this
    # script writes. No plotting lives here.

    waveform_file = WAVEFORM_PATH
    if not waveform_file.exists():
        raise FileNotFoundError(f"Waveform file not found: {waveform_file}")

    waveforms, pulse_widths, t_ms, fs = load_ctms_waveforms(waveform_file)
    # 30 µs func for resolving depol initiation nodes (built against base_cfg's grid).
    single = replace(base_cfg, target_pws_us=(30,))
    funcs30 = build_waveform_funcs(waveforms, pulse_widths, t_ms, single)[0][30]
    # wvfrm columns for the parent-side SDTC fit.
    _f, wvfrm_cols = build_waveform_funcs(waveforms, pulse_widths, t_ms, base_cfg)

    print(f"Parameter sensitivity analysis (exp1) — model {base_cfg.fiber_model}, "
          f"d={base_cfg.diameter} µm")
    print(f"Started:   {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"Config:    dt={base_cfg.dt} ms, tstop={base_cfg.tstop} ms, "
          f"tol={base_cfg.termination_tolerance} {base_cfg.termination_mode}, "
          f"bounds {base_cfg.stimamp_bottom}..{base_cfg.stimamp_top} V/m")
    print(f"Sweeps:    {sweep_names}")
    print(f"Output:    {results_root}")

    tasks, skipped = build_tasks(sweep_names, base_cfg, results_root, funcs30)
    if skipped:
        print(f"Resume:    {len(skipped)} conditions already on disk, skipped.")
    print(f"Tasks:     {len(tasks)} (condition, pulse-width) searches, "
          f"{args.workers} workers")
    if not tasks:
        print("Nothing to do — all requested conditions already computed.")
    else:
        results_root.mkdir(parents=True, exist_ok=True)
        # Group results per condition; write JSON + fit when all 4 pws are in.
        pending = {}  # (sweep,label) -> list of pw results
        need = {}     # (sweep,label) -> (cond, cfg)
        for t in tasks:
            key = (t["sweep"], t["cond"]["label"])
            need[key] = (t["cond"], t["cfg"])
            pending.setdefault(key, [])

        t0 = datetime.now()
        with ProcessPoolExecutor(
                max_workers=args.workers,
                initializer=_init_worker,
                initargs=(str(waveform_file),)) as ex:
            determinism_selfcheck(base_cfg, str(waveform_file), ex)

            done_conditions = 0
            futures = [ex.submit(run_task, t) for t in tasks]
            for fut in as_completed(futures):
                r = fut.result()
                key = (r["sweep"], r["label"])
                pending[key].append(r)
                if len(pending[key]) == len(PW_ORDER):
                    cond, cfg = need[key]
                    doc = assemble_condition(r["sweep"], cond, cfg,
                                             pending[key], wvfrm_cols, fs)
                    out = condition_json_path(results_root, *key)
                    out.parent.mkdir(parents=True, exist_ok=True)
                    with open(out, "w", encoding="utf-8") as f:
                        json.dump(doc, f, indent=2, default=str)
                    done_conditions += 1
                    print(f"  [{done_conditions}] {key[0]}/{key[1]}: "
                          f"SDTC {doc['sdtc_us']:.1f} µs, Rh {doc['rheobase_Vpm']:.4f} V/m")
        wall = (datetime.now() - t0).total_seconds()
        print(f"Compute:   {wall:.0f} s wall for {len(tasks)} tasks "
              f"({len(tasks)/wall:.2f} tasks/s)")

    # Tables from disk (covers resumed + freshly computed).
    for sweep in sweep_names:
        res = load_sweep(results_root, sweep)
        if res:
            print_sweep_table(res, sweep)

    print(f"\nFinished:  {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"Results:   {results_root}")


if __name__ == "__main__":
    main()
