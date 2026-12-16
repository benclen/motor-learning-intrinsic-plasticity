"""Experiment 2: mechanistic fingerprint at matched ΔRh (PENA axon model).

Paper items: Fig 5f, and the model numbers in Results ("An axon model supports...":
ΔSDTC +4.2% for gNaP / Vm / gK, +3.5% for gNaT, +1.1% for axon diameter, against the
observed +5.3%; the resting-potential shifts at the matched values, +0.42 / +0.37 /
+0.29 / +0.08 / +0.02 mV) and the Methods matching procedure (Illinois, 0.003 pp).

Inputs:
  results/tms/stats/model_targets.json            observed ΔRh / ΔSDTC (median, APB), written
                                                  by code/tms/analysis/model_targets.m
  results/model/exp1_sensitivity_d3.66_dt0.5us/   exp1's sweeps, which supply the brackets
  data/resources/ctms_wvfrm_2025.mat
Outputs: results/model/exp2_fingerprint_d3.66_dt0.5us/exp2_summary.json
Run time: about 30 min on 6 workers (laptop).

**What it does.** For each of the five mechanisms, find the parameter value that
reproduces the *observed rheobase change* (−4.9%, group median), then report the ΔSDTC
that comes with it. That is Fig. 5f: every mechanism placed on a common footing,
compared against the observed (median) ΔSDTC = +5.3%.

**Observed targets.** Read from results/tms/stats/model_targets.json (−4.8617 / +5.2569) and
rounded to one decimal place (−4.9 / +5.3), the values the paper quotes and the
paper's run used. The unrounded values are recorded in the summary as well.

**Why ΔRh and not ΔSDTC.** Matching on ΔRh puts every mechanism on the same footing;
ΔSDTC is then the outcome compared with the data. Lowering rheobase needs gNaP, gNaT,
Vm and diameter *up* and gK *down*. Brackets are not hardcoded: they are read from
exp1's sweep, which spans the matched point for all five mechanisms.

**Root finding.** ΔRh is smooth and monotone in every parameter and exp1 supplies a
bracketing pair, so this uses safeguarded false position (Illinois) — 2–4 evaluations
per mechanism. The bracket is never left, so a non-monotonicity cannot send the search
off to infinity.

**Parallelism.** One shared ``ProcessPoolExecutor``; the five mechanisms are driven
concurrently by parent threads, each submitting its 4 (pulse-width) tasks per
evaluation and blocking on them. ~20 tasks in flight, so 6 workers stay saturated.

Usage (from model/):
  .venv/Scripts/python.exe experiments/exp2_fingerprint.py              # production
  .venv/Scripts/python.exe experiments/exp2_fingerprint.py --mechanism nap

The fingerprint panel is drawn by experiments/plot_panels.py, which reads the
exp2_summary.json this script writes.
"""

import sys
import json
import argparse
import threading
from pathlib import Path
from dataclasses import replace, asdict
from datetime import datetime
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

# Force UTF-8 stdout so µ / → / Δ don't crash on Windows cp1252 consoles / redirects.
try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

import numpy as np

try:
    from axon_sdtc import (
        SimConfig, TARGETS_PATH, WAVEFORM_PATH,
        baseline_initiation_node, build_axon_fiber, build_waveform_funcs,
        est_time_constant, find_threshold_Vpm, load_ctms_waveforms,
        project_relative, results_dir, set_node_vm,
    )
    from axon_sdtc.config import axon_diameter, validate_diameter
except ModuleNotFoundError:  # pragma: no cover - fallback if not pip-installed
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from axon_sdtc import (
        SimConfig, TARGETS_PATH, WAVEFORM_PATH,
        baseline_initiation_node, build_axon_fiber, build_waveform_funcs,
        est_time_constant, find_threshold_Vpm, load_ctms_waveforms,
        project_relative, results_dir, set_node_vm,
    )
    from axon_sdtc.config import axon_diameter, validate_diameter

# Share exp1's sweep metadata, modifiers and degenerate-fit test so the two
# experiments cannot silently diverge (the whole point of the core module). Import the
# module (not just names) so main() can rebind its SWEEPS global for a non-default
# base config — load_sweep lives in exp1 and orders results by exp1's SWEEPS.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import exp1_parameter_sensitivity as _exp1  # noqa: E402
from exp1_parameter_sensitivity import (  # noqa: E402
    PW_ORDER, SWEEPS, _SCALE_FN, get_sweeps, is_degenerate_fit, load_sweep,
)


# -----------------------------------------------------------------------
# Observed targets — read from the TMS analysis, not hard-coded
# -----------------------------------------------------------------------

def load_observed_targets(path=TARGETS_PATH):
    """Observed median % changes (APB) from results/tms/stats/model_targets.json.

    Returns ``(d_rh_pct, d_sdtc_pct, unrounded)``. The first two are rounded to one
    decimal place: the paper quotes −4.9% / +5.3%, and every model number in it was
    produced with exactly those targets. ``unrounded`` holds the file's values.
    """
    with open(path, encoding="utf-8") as f:
        targets = json.load(f)
    d_rh = round(targets["d_rheobase_pct"], 1)
    d_sdtc = round(targets["d_sdtc_pct"], 1)
    unrounded = {"d_rh_pct": targets["d_rheobase_pct"],
                 "d_sdtc_pct": targets["d_sdtc_pct"]}
    return d_rh, d_sdtc, unrounded


OBSERVED_D_RH_PCT, OBSERVED_D_SDTC_PCT, OBSERVED_UNROUNDED = load_observed_targets()


# -----------------------------------------------------------------------
# Mechanism definitions — brackets come from exp1, not from here
# -----------------------------------------------------------------------

MECHANISMS = {
    # ``fmt`` is the record format (goes in the JSON and the printed table).
    "nap":      {"sweep": "nap",      "param_label": "gNaP (× baseline)",  "fmt": "{:.4f}×"},
    "nat":      {"sweep": "nat",      "param_label": "gNaT (× baseline)",  "fmt": "{:.4f}×"},
    "k":        {"sweep": "k",        "param_label": "gK (× baseline)",    "fmt": "{:.4f}×"},
    "depol":    {"sweep": "depol",    "param_label": "achieved ΔVm (mV)",  "fmt": "{:+.4f} mV"},
    "diameter": {"sweep": "diameter", "param_label": "diameter (µm)",      "fmt": "{:.4f} µm"},
}


def mech_cfg(base_cfg, mech, param):
    """Config for one evaluation — only `diameter` changes the geometry."""
    if mech == "diameter":
        return replace(base_cfg, diameter=float(param))
    return base_cfg


def apply_mechanism(fiber, cfg, mech, param, init_node):
    """Apply a mechanism at `param` to a freshly built fibre; return its info dict."""
    if mech in _SCALE_FN:
        _SCALE_FN[mech](fiber, float(param))
        return None
    if mech == "depol":
        return set_node_vm(fiber, cfg=cfg, target_delta_mV=float(param),
                           node="initiation", init_node=init_node)
    if mech in ("diameter", "baseline"):
        return None  # diameter is baked into cfg; baseline needs nothing
    raise ValueError(f"Unknown mechanism {mech!r}")


# -----------------------------------------------------------------------
# Brackets from exp1
# -----------------------------------------------------------------------

def bracket_from_exp1(exp1_root, mech, target_d_rh):
    """Tightest adjacent pair of exp1 sweep points bracketing `target_d_rh`.

    Returns ``(a, f_a, b, f_b, note)`` with ``f = ΔRh(param) − target`` and
    ``f_a * f_b < 0``. Raises if exp1 has not been run, or if its range does not
    span the target — a real finding about the sweep range, not something to
    paper over by extrapolating.
    """
    sweep = MECHANISMS[mech]["sweep"]
    results = load_sweep(exp1_root, sweep)
    if not results:
        raise FileNotFoundError(
            f"No exp1 results for sweep '{sweep}' under {exp1_root}. "
            "exp2 takes its brackets from exp1 — run exp1 at these settings first.")

    base_label = SWEEPS[sweep]["baseline_label"]
    base = next((r for r in results if r["label"] == base_label), None)
    if base is None:
        raise RuntimeError(f"exp1 sweep '{sweep}' has no baseline condition {base_label}.")

    pts = []
    for r in results:
        if r.get("exclude_common_axis") or is_degenerate_fit(r):
            continue
        d_rh = (r["rheobase_Vpm"] - base["rheobase_Vpm"]) / base["rheobase_Vpm"] * 100
        pts.append((r["sweep_x"], d_rh - target_d_rh, r["label"]))
    pts.sort(key=lambda p: p[0])

    best = None
    for (xa, fa, la), (xb, fb, lb) in zip(pts, pts[1:]):
        if fa == 0.0:
            return xa, fa, xa, fa, f"exp1 point {la} is already exact"
        if fa * fb < 0 and (best is None or abs(xb - xa) < abs(best[2] - best[0])):
            best = (xa, fa, xb, fb, f"exp1 points {la} .. {lb}")
    if best is None:
        span = f"ΔRh spans {min(p[1] for p in pts) + target_d_rh:+.2f}%..{max(p[1] for p in pts) + target_d_rh:+.2f}%"
        raise RuntimeError(
            f"exp1's '{sweep}' sweep does not bracket ΔRh = {target_d_rh:+.2f}% ({span}). "
            "Widen the sweep rather than extrapolating.")
    return best


# -----------------------------------------------------------------------
# Worker (spawned process; args must be picklable)
# -----------------------------------------------------------------------

_WF = None  # per-worker cache: (waveforms, pulse_widths, t_ms, fs)


def _init_worker(waveform_path):
    global _WF
    _WF = load_ctms_waveforms(waveform_path)


def run_task(task):
    """One (mechanism, param, pulse-width) threshold search."""
    cfg = task["cfg"]
    pw = task["pw"]

    waveforms, pulse_widths, t_ms, fs = _WF
    single = replace(cfg, target_pws_us=(pw,))
    funcs, _cols = build_waveform_funcs(waveforms, pulse_widths, t_ms, single)

    fiber = build_axon_fiber(cfg)
    info = apply_mechanism(fiber, cfg, task["mech"], task["param"], task["init_node"])
    res = find_threshold_Vpm(fiber, funcs[pw], cfg)

    return {
        "mech": task["mech"], "param": task["param"], "pw": pw,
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
# One S-D curve = 4 pooled tasks + the parent-side SDTC fit
# -----------------------------------------------------------------------

def run_sd_curve_pooled(ex, mech, param, base_cfg, init_node, wvfrm_cols, fs):
    """Submit the four pulse widths for one condition and assemble the fit."""
    cfg = mech_cfg(base_cfg, mech, param)
    futures = {pw: ex.submit(run_task, {"mech": mech, "param": param, "cfg": cfg,
                                        "pw": pw, "init_node": init_node})
               for pw in PW_ORDER}
    by_pw = {pw: f.result() for pw, f in futures.items()}

    pws = list(PW_ORDER)
    thresholds = [by_pw[pw]["threshold_Vpm"] for pw in pws]
    wvfrm_matrix = np.column_stack([wvfrm_cols[pw] for pw in pws])
    tau_us, rheobase, cost = est_time_constant(
        thresholds=thresholds, fs=fs, waveforms=wvfrm_matrix,
        tau_m0=200e-6, mt_b0=float(np.min(thresholds)), mt_b_lb=0.001,
    )

    first = by_pw[pws[0]]
    return {
        "param": float(param),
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
        "modifier_info": first["modifier_info"],
        "diameter": cfg.diameter,
    }


# -----------------------------------------------------------------------
# Safeguarded false position (Illinois)
# -----------------------------------------------------------------------

def solve_illinois(fn, a, fa, b, fb, *, tol, xtol=1e-9, max_iter=8):
    """Root-find on a bracket with the Illinois modification of false position.

    ``fn(x) -> (f, record)``. The bracket ``[a, b]`` is maintained at every step and
    a proposal outside it falls back to bisection, so the search cannot run away on a
    local non-monotonicity. Illinois halving of the retained endpoint's f-value
    prevents the one-sided stagnation plain regula falsi suffers on convex functions
    — relevant here because ΔRh(param) is noticeably convex for `nat` and `diameter`.

    Returns ``(x, f, evals, converged, reason)``. ``converged`` is reported honestly.
    """
    evals = []
    x = fx = None
    side = 0
    for _ in range(max_iter):
        denom = fb - fa
        x = 0.5 * (a + b) if denom == 0 else (a * fb - b * fa) / denom
        lo, hi = (a, b) if a < b else (b, a)
        if not (lo < x < hi):
            x = 0.5 * (a + b)

        fx, rec = fn(x)
        evals.append(rec)

        if abs(fx) <= tol:
            return x, fx, evals, True, "residual within tolerance"

        if fa * fx < 0:
            b, fb = x, fx
            if side == -1:
                fa *= 0.5
            side = -1
        else:
            a, fa = x, fx
            if side == +1:
                fb *= 0.5
            side = +1

        if abs(b - a) <= xtol:
            return x, fx, evals, False, f"bracket collapsed to {abs(b - a):.3g} above tolerance"

    return x, fx, evals, False, f"max_iter ({max_iter}) reached"



# -----------------------------------------------------------------------
# Per-mechanism driver (runs in a parent thread)
# -----------------------------------------------------------------------

_PRINT_LOCK = threading.Lock()


def _say(msg):
    with _PRINT_LOCK:
        print(msg, flush=True)


def solve_mechanism(ex, mech, base_cfg, init_node, wvfrm_cols, fs, baseline,
                    exp1_root, target, tol, max_iter):
    """Match one mechanism to ΔRh = `target`; return its full record.

    The bracket is the tightest bracketing pair of exp1's sweep points.
    """
    trace = []

    def fn(param):
        rec = run_sd_curve_pooled(ex, mech, param, base_cfg, init_node, wvfrm_cols, fs)
        rec["d_sdtc_pct"] = (rec["sdtc_us"] - baseline["sdtc_us"]) / baseline["sdtc_us"] * 100
        rec["d_rh_pct"] = ((rec["rheobase_Vpm"] - baseline["rheobase_Vpm"])
                           / baseline["rheobase_Vpm"] * 100)
        rec["residual_pp"] = rec["d_rh_pct"] - target
        rec["degenerate_fit"] = bool(is_degenerate_fit(rec))
        trace.append(rec)
        _say(f"  [{mech:>8}] eval {len(trace)}: param={param:.6g}  "
             f"ΔRh={rec['d_rh_pct']:+.4f}%  (residual {rec['residual_pp']:+.4f} pp)  "
             f"ΔSDTC={rec['d_sdtc_pct']:+.4f}%")
        return rec["residual_pp"], rec

    a, fa, b, fb, note = bracket_from_exp1(exp1_root, mech, target)
    _say(f"  [{mech:>8}] bracket {a:.5g} .. {b:.5g}  "
         f"(ΔRh {fa + target:+.3f}% .. {fb + target:+.3f}%)  [{note}]")

    if a == b:  # an exp1 point landed exactly on the target (not expected, but free to handle)
        f0, rec = fn(a)
        x, fx, converged, reason = a, f0, abs(f0) <= tol, "exp1 point already exact"
    else:
        x, fx, _evals, converged, reason = solve_illinois(
            fn, a, fa, b, fb, tol=tol, max_iter=max_iter)

    matched = min(trace, key=lambda r: abs(r["residual_pp"]))
    ratio = (abs(matched["d_sdtc_pct"] / matched["d_rh_pct"])
             if abs(matched["d_rh_pct"]) > 1e-9 else float("nan"))

    record = {
        "mechanism": mech,
        "param_label": MECHANISMS[mech]["param_label"],
        "param_value": matched["param"],
        "param_display": MECHANISMS[mech]["fmt"].format(matched["param"]),
        "target_d_rh_pct": target,
        "tolerance_pp": tol,
        "d_rh_pct": matched["d_rh_pct"],
        "d_sdtc_pct": matched["d_sdtc_pct"],
        "residual_pp": matched["residual_pp"],
        "coupling_ratio": ratio,
        "converged": bool(converged and abs(matched["residual_pp"]) <= tol),
        "stop_reason": reason,
        "n_evaluations": len(trace),
        "bracket": {"lo": a, "hi": b, "note": note},
        "sdtc_us": matched["sdtc_us"],
        "rheobase_Vpm": matched["rheobase_Vpm"],
        "fit_cost": matched["fit_cost"],
        "degenerate_fit": matched["degenerate_fit"],
        "sd_curve": matched["sd_curve"],
        "settled_vm_mV": matched["settled_vm_mV"],
        "drift_mV": matched["drift_mV"],
        "stable": matched["stable"],
        "initiation_nodes": matched["initiation_nodes"],
        "n_sims": matched["n_sims"],
        "n_propagation_warnings": matched["n_propagation_warnings"],
        "modifier_info": matched["modifier_info"],
        "diameter": matched["diameter"],
        # internodal axon diameter of the matched fibre (diameter mechanism's axis)
        "axon_diameter": axon_diameter(base_cfg.fiber_model, matched["diameter"]),
        "evaluations": trace,
    }
    flag = "" if record["converged"] else f"   ** NOT CONVERGED: {reason} **"
    _say(f"  [{mech:>8}] MATCHED {record['param_display']}  "
         f"ΔRh={record['d_rh_pct']:+.4f}%  ΔSDTC={record['d_sdtc_pct']:+.4f}%  "
         f"|r|={ratio:.3f}  ({len(trace)} evals){flag}")
    return record


# -----------------------------------------------------------------------
# Reporting
# -----------------------------------------------------------------------

def print_summary(summary):
    res = summary["results"]
    tgt = summary["target_d_rh_pct"]
    print(f"\n{'='*94}")
    print(f"EXP2 FINGERPRINT — matched to ΔRh = {tgt:+.2f}% "
          f"(tolerance ±{summary['tolerance_pp']:.3f} pp)")
    print(f"observed: ΔSDTC {OBSERVED_D_SDTC_PCT:+.2f}%  ΔRh {tgt:+.2f}%  "
          f"|r| {abs(OBSERVED_D_SDTC_PCT / tgt):.3f}")
    print(f"baseline: SDTC {summary['baseline']['sdtc_us']:.2f} µs  "
          f"Rh {summary['baseline']['rheobase_Vpm']:.6f} V/m")
    print("=" * 94)
    hdr = (f"{'Mechanism':<11} {'Matched value':>16} {'ΔSDTC%':>9} {'ΔRh%':>9} "
           f"{'resid pp':>9} {'|r|':>6} {'SDTC µs':>9} {'evals':>6} {'conv':>5}")
    print(hdr); print("-" * len(hdr))
    for e in res:
        print(f"{e['mechanism']:<11} {e['param_display']:>16} "
              f"{e['d_sdtc_pct']:>+9.2f} {e['d_rh_pct']:>+9.3f} "
              f"{e['residual_pp']:>+9.4f} {e['coupling_ratio']:>6.3f} "
              f"{e['sdtc_us']:>9.1f} {e['n_evaluations']:>6d} "
              f"{'YES' if e['converged'] else 'NO':>5}")
    print("-" * len(hdr))
    print(f"{'observed':<11} {'—':>16} {OBSERVED_D_SDTC_PCT:>+9.2f} {tgt:>+9.3f}"
          f"{'':>10} {abs(OBSERVED_D_SDTC_PCT / tgt):>6.3f}")

    print("\nΔthreshold vs pulse width at the matched value "
          "(how evenly threshold moves across pulse widths):")
    base_thr = dict(zip(summary["baseline"]["sd_curve"]["pulse_widths_us"],
                        summary["baseline"]["sd_curve"]["thresholds_Vpm"]))
    print(f"  {'Mechanism':<11}" + "".join(f"{pw:>9d} µs" for pw in PW_ORDER)
          + f"{'tilt (120−30)':>16}")
    for e in res:
        thr = dict(zip(e["sd_curve"]["pulse_widths_us"], e["sd_curve"]["thresholds_Vpm"]))
        d = {pw: (thr[pw] - base_thr[pw]) / base_thr[pw] * 100 for pw in PW_ORDER}
        tilt = d[PW_ORDER[-1]] - d[PW_ORDER[0]]
        print(f"  {e['mechanism']:<11}" + "".join(f"{d[pw]:>+11.2f}" for pw in PW_ORDER)
              + f"{tilt:>+16.2f} pp")

    depol = next((e for e in res if e["mechanism"] == "depol"), None)
    if depol and depol.get("modifier_info"):
        i = depol["modifier_info"]
        print(f"\ndepol solver at the matched point: target ΔVm {depol['param_value']:+.5f} mV -> "
              f"achieved {i['achieved_delta_mV']:+.5f} mV at node {i['target_node']} "
              f"(centre {i['achieved_vm_centre_mV']:.5f} mV, nominal shift "
              f"{i['nominal_shift_mV']:+.5f} mV, "
              f"{'converged' if i['converged'] else 'NOT CONVERGED'})")

    bad = [e for e in res if not e["stable"]]
    if bad:
        print(f"\nWARNING: not resting-stable at the matched value: "
              f"{', '.join(e['mechanism'] for e in bad)}")
    degen = [e for e in res if e["degenerate_fit"]]
    if degen:
        print(f"\nWARNING: degenerate SDTC fit at the matched value: "
              f"{', '.join(e['mechanism'] for e in degen)}")



# -----------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(description="Exp2: PENA mechanistic fingerprint at matched ΔRh")
    p.add_argument("--mechanism", default=None, choices=list(MECHANISMS),
                   help="Run only one mechanism")
    # Tolerance on ΔRh, in percentage points. NOT the same thing as
    # SimConfig.termination_tolerance, which is PyFibers' threshold-bisection stopping
    # criterion (1e-3 PERCENT, ~1e-5 relative) applied to each individual threshold
    # search. This one is the residual the ΔRh root-find must reach.
    #
    # It is set by the *comparison* the figure makes, not by the target's own precision:
    # the membrane mechanisms sit within ~0.1-0.4 pp of each other in ΔSDTC, and a
    # residual ΔRh error propagates into ΔSDTC through the local coupling |r| ~ 0.9
    # roughly 1:1. 0.003 pp is ~2x the ΔRh numerical floor (~0.0014 pp) set by the
    # threshold resolution, i.e. the tightest value clear of noise.
    p.add_argument("--tol", type=float, default=0.003,
                   help="Convergence tolerance on ΔRh, in percentage points (default 0.003)")
    p.add_argument("--max-iter", type=int, default=8)
    p.add_argument("--diameter", type=float, default=SimConfig().diameter,
                   help="Base fibre diameter in µm (default 3.66; the diameter mechanism varies it)")
    p.add_argument("--dt", type=float, default=None,
                   help="Timestep in ms (default SimConfig 0.0005; 0.001 = dev, NOT quotable)")
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--outdir", default=None)
    p.add_argument("--exp1-dir", default=None,
                   help="exp1 results dir supplying the brackets (default: matching dt tag)")
    args = p.parse_args()

    base_cfg = replace(SimConfig(), diameter=args.diameter)
    if args.dt is not None:
        base_cfg = replace(base_cfg, dt=args.dt)
    validate_diameter(base_cfg.fiber_model, base_cfg.diameter)
    target = OBSERVED_D_RH_PCT

    # Rebuild the sweep set for this base config and rebind BOTH modules' SWEEPS globals:
    # exp2's own (used by bracket_from_exp1) and exp1's (load_sweep, imported from exp1,
    # orders results by exp1.SWEEPS). Without this, the diameter sweep's labels would not
    # match a non-default base diameter and bracketing would silently find no diameter
    # points.
    global SWEEPS
    SWEEPS = get_sweeps(base_cfg)
    _exp1.SWEEPS = SWEEPS

    results_root = Path(args.outdir) if args.outdir else results_dir(
        base_cfg, "exp2_fingerprint")
    exp1_root = Path(args.exp1_dir) if args.exp1_dir else results_dir(
        base_cfg, "exp1_sensitivity")
    summary_path = results_root / "exp2_summary.json"
    # The fingerprint figure is produced by experiments/plot_panels.py, which reads
    # exp2_summary.json — no plotting lives here.

    mechs = [args.mechanism] if args.mechanism else list(MECHANISMS)

    waveform_file = WAVEFORM_PATH
    if not waveform_file.exists():
        raise FileNotFoundError(f"Waveform file not found: {waveform_file}")

    print("Exp2: PENA mechanistic fingerprint at matched ΔRh")
    print(f"Started:    {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"Config:     dt={base_cfg.dt} ms, tstop={base_cfg.tstop} ms, "
          f"tol={base_cfg.termination_tolerance} {base_cfg.termination_mode}, "
          f"bounds {base_cfg.stimamp_bottom}..{base_cfg.stimamp_top} V/m")
    print(f"Targets:    ΔRh {OBSERVED_D_RH_PCT:+.1f}%, ΔSDTC {OBSERVED_D_SDTC_PCT:+.1f}% "
          f"(from {project_relative(TARGETS_PATH)}: "
          f"{OBSERVED_UNROUNDED['d_rh_pct']:+.4f}% / {OBSERVED_UNROUNDED['d_sdtc_pct']:+.4f}%, "
          "rounded to 1 dp)")
    print(f"Target:     ΔRh = {target:+.2f}%  (±{args.tol} pp "
          f"= {abs(args.tol / target) * 100:.2f}% relative)")
    print(f"Mechanisms: {mechs}")
    print(f"Brackets:   {exp1_root}")
    print(f"Output:     {results_root}")
    if base_cfg.dt != SimConfig().dt:
        print("  ** dt is not the production value — no number from this run may be "
              "quoted. **")

    results_root.mkdir(parents=True, exist_ok=True)
    waveforms, pulse_widths, t_ms, fs = load_ctms_waveforms(waveform_file)
    _funcs, wvfrm_cols = build_waveform_funcs(waveforms, pulse_widths, t_ms, base_cfg)

    # exp1's stored baseline: the cross-check target, and the depol initiation node.
    exp1_nap = load_sweep(exp1_root, "nap")
    exp1_base = next((r for r in exp1_nap if r["label"] == SWEEPS["nap"]["baseline_label"]), None)
    # The initiation node is needed for the depol mechanism.
    need_init = "depol" in mechs
    init_node = None
    if need_init:
        exp1_depol = load_sweep(exp1_root, "depol")
        info = next((r["modifier_info"] for r in exp1_depol
                     if r.get("modifier_info")), None)
        if info is not None:
            init_node = int(info["target_node"])
            print(f"Init node:  {init_node} (from exp1's depol solver record)")

    t0 = datetime.now()
    with ProcessPoolExecutor(max_workers=args.workers,
                             initializer=_init_worker,
                             initargs=(str(waveform_file),)) as ex:
        if init_node is None and need_init:
            print("Init node:  resolving from a baseline threshold search "
                  "(exp1 record unavailable)...")
            func30 = build_waveform_funcs(waveforms, pulse_widths, t_ms,
                                          replace(base_cfg, target_pws_us=(30,)))[0][30]
            init_node = baseline_initiation_node(base_cfg, func30)
            print(f"Init node:  {init_node}")

        # --- baseline ---------------------------------------------------
        print("\nBaseline...")
        baseline = run_sd_curve_pooled(ex, "baseline", 1.0, base_cfg, init_node,
                                       wvfrm_cols, fs)
        baseline["source"] = "recomputed"
        print(f"  SDTC {baseline['sdtc_us']:.4f} µs, "
              f"Rh {baseline['rheobase_Vpm']:.6f} V/m, "
              f"thresholds {['%.6f' % t for t in baseline['sd_curve']['thresholds_Vpm']]}")
        if exp1_base is not None:
            d_thr = max(abs(a - b) for a, b in zip(
                baseline["sd_curve"]["thresholds_Vpm"],
                exp1_base["sd_curve"]["thresholds_Vpm"]))
            agree = "EXACT" if d_thr == 0.0 else f"max |Δ| = {d_thr:.3g} V/m"
            print(f"  cross-check vs exp1 baseline: {agree} "
                  f"(SDTC Δ {baseline['sdtc_us'] - exp1_base['sdtc_us']:+.3g} µs)")

        # --- five mechanisms, driven concurrently over the shared pool ----
        print(f"\nMatching {len(mechs)} mechanism(s), {args.workers} workers "
              f"({len(mechs) * len(PW_ORDER)} tasks in flight per round):")
        records = {}
        with ThreadPoolExecutor(max_workers=len(mechs)) as drivers:
            futs = {m: drivers.submit(solve_mechanism, ex, m, base_cfg, init_node,
                                      wvfrm_cols, fs, baseline, exp1_root,
                                      target, args.tol, args.max_iter)
                    for m in mechs}
            for m, fut in futs.items():
                try:
                    records[m] = fut.result()
                except Exception as e:  # keep the other four
                    _say(f"  [{m:>8}] FAILED: {type(e).__name__}: {e}")

    wall = (datetime.now() - t0).total_seconds()
    ordered = [records[m] for m in MECHANISMS if m in records]
    # A partial summary (some mechanisms failed) is still written — that is deliberate.
    # An empty one is not: it would overwrite a good exp2_summary.json with nothing.
    if not ordered:
        raise SystemExit(f"Every mechanism failed; {summary_path} left untouched.")
    n_evals = sum(r["n_evaluations"] for r in ordered)
    print(f"\nCompute:   {wall:.0f} s wall, {n_evals} S-D curves "
          f"({n_evals * len(PW_ORDER) + len(PW_ORDER)} threshold searches)")

    summary = {
        "experiment": "exp2_fingerprint",
        "target_d_rh_pct": target,
        "tolerance_pp": args.tol,
        "observed": {"d_sdtc_pct": OBSERVED_D_SDTC_PCT,
                     "d_rh_pct": OBSERVED_D_RH_PCT},
        "observed_unrounded": OBSERVED_UNROUNDED,
        "observed_source": project_relative(TARGETS_PATH),
        "timestamp": datetime.now().isoformat(),
        "wall_seconds": wall,
        "exp1_bracket_source": project_relative(exp1_root),
        "baseline": baseline,
        "config": asdict(base_cfg),
        "results": ordered,
    }
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"Saved:     {summary_path}")

    print_summary(summary)
    print("\nFingerprint panel: run experiments/plot_panels.py")
    print(f"Finished:  {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")


if __name__ == "__main__":
    main()
