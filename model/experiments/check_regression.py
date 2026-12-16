"""Regression check for the axon_sdtc core: run it before trusting any model output.

Paper items: none directly. It confirms the model code still reproduces reference
values, so a changed library version or an accidental edit cannot pass unnoticed.
If it fails, STOP — do not adjust the expected values to match the output.

Two parts:

1. **MRG reference.** Reproduces the measured
   dt convergence table to 1e-4 V/m and asserts reference gating / geometry values for
   the 10 µm MRG_INTERPOLATION fibre, the model the core was first validated on. The
   MRG fibre is used only here; it shares every line of the core code with PENA, which
   differs only in PyFibers' geometry/conductance tables.
2. **PENA production baseline.** Builds the paper's baseline
   fibre (PENA, 3.66 µm, dt 0.5 µs; SimConfig defaults) and checks its four thresholds,
   SDTC, rheobase and settled resting potential against the baseline of the run that
   produced the paper's numbers (exp2_summary.json, 14 Oct 2026), plus the geometry
   quoted in Methods.

Usage (from model/):
  .venv/Scripts/python.exe experiments/check_regression.py            # full check
  .venv/Scripts/python.exe experiments/check_regression.py --quick    # dt=0.002 row only
"""

import argparse
import sys
from dataclasses import replace

# Windows consoles / redirected files default to cp1252, which cannot encode
# characters like Δ or → used below. Force UTF-8 so background runs don't crash.
try:
    sys.stdout.reconfigure(encoding="utf-8")
    sys.stderr.reconfigure(encoding="utf-8")
except Exception:
    pass

import numpy as np
from neuron import h

from axon_sdtc import (
    SimConfig,
    build_axon_fiber,
    build_waveform_funcs,
    find_threshold_Vpm,
    load_ctms_waveforms,
    measure_settled_vm,
    run_sd_curve,
)

# ---------------------------------------------------------------------------
# Part 1: MRG reference
# ---------------------------------------------------------------------------

# Measured reference table (from when the core was first validated), produced with absolute
# tolerance 1e-4 V/m, bounds (-80, -20), 10 µm, 25 nodes, pulse_start=0.1, tstop=2.
# Columns: dt, [30, 60, 90, 120] µs thresholds, SDTC µs, rheobase V/m.
REF_TABLE = {
    0.002:   {"thr": [59.93207, 33.99784, 26.60092, 24.05570], "sdtc": 499.98, "rh": 3.0472},
    0.001:   {"thr": [59.37915, 33.82973, 26.48877, 23.96295], "sdtc": 475.07, "rh": 3.1758},
    0.0005:  {"thr": [59.10240, 33.74481, 26.43281, 23.91651], "sdtc": 462.46, "rh": 3.2459},
    0.00025: {"thr": [58.96479, 33.70273, 26.40506, 23.89348], "sdtc": 457.14, "rh": 3.2759},
}

THR_TOL = 1e-4   # V/m — required agreement

REF_SCALARS = {
    "settled_vm_mV": -79.960142,
    "tau_s": 28.57,
    "s": 0.0433578,
    "mp": 0.203252,
    "h": 0.619395,
    "n_sections": 265,
    "n_nodes": 25,
    "n_active_nodes": 23,
    "delta_z": 1122.3,
    "total_length_deltaz": 26935.2,   # delta_z * (nodecount - 1)
}


def _mrg_config():
    """The MRG 10 µm config the reference values were measured with."""
    return replace(SimConfig(), fiber_model="MRG_INTERPOLATION", diameter=10.0,
                   stimamp_top=-200.0, stimamp_bottom=-10.0)


def _regression_config(dt):
    """Config matching the measured reference table's conditions."""
    return replace(
        _mrg_config(),
        dt=dt,
        termination_mode="absolute",
        termination_tolerance=1e-4,
        stimamp_top=-80.0,
        stimamp_bottom=-20.0,
    )


def check_reference_scalars():
    print("=" * 72)
    print("MRG reference scalar checks (10 µm, dt=0.0005)")
    print("=" * 72)
    cfg = _mrg_config()
    fiber = build_axon_fiber(cfg)

    n_sections = len(fiber.coordinates)
    n_nodes = len(fiber)
    n_active = sum(1 for node in fiber if "passive" not in node.name())
    delta_z = fiber.delta_z
    total_len_deltaz = delta_z * (n_nodes - 1)

    settled = measure_settled_vm(fiber, cfg)
    seg = fiber[len(fiber) // 2](0.5).axnode_myel

    measured = {
        "settled_vm_mV": settled,
        "tau_s": seg.tau_s,
        "s": seg.s,
        "mp": seg.mp,
        "h": seg.h,
        "n_sections": n_sections,
        "n_nodes": n_nodes,
        "n_active_nodes": n_active,
        "delta_z": delta_z,
        "total_length_deltaz": total_len_deltaz,
    }

    tol = {
        "settled_vm_mV": 1e-4, "tau_s": 0.02, "s": 1e-6, "mp": 1e-5, "h": 1e-5,
        "n_sections": 0, "n_nodes": 0, "n_active_nodes": 0,
        "delta_z": 0.1, "total_length_deltaz": 0.1,
    }
    ok = True
    for k, exp in REF_SCALARS.items():
        got = measured[k]
        agree = abs(got - exp) <= tol[k]
        ok = ok and agree
        flag = "OK " if agree else "FAIL"
        print(f"  [{flag}] {k:24s} expected {exp:>14} got {got:>18.6g}")
    print(f"  fiber.length (reported) = {fiber.length:.4f} µm "
          f"(note: != delta_z*(n-1) = {total_len_deltaz:.4f})")
    return ok


def check_default_bounds_bracket():
    print("=" * 72)
    print("MRG config bounds (-200, -10) bracket at all 4 pulse widths")
    print("=" * 72)
    cfg = _mrg_config()
    waveforms, pws, t_ms, fs = load_ctms_waveforms()
    funcs, _cols = build_waveform_funcs(waveforms, pws, t_ms, cfg)
    ok = True
    for pw in cfg.target_pws_us:
        fiber = build_axon_fiber(cfg)
        try:
            res = find_threshold_Vpm(fiber, funcs[pw], cfg)
            print(f"  [OK ] PW {pw:3d} µs -> {res.threshold_Vpm:.4f} V/m "
                  f"(brackets within [10, 200])")
        except RuntimeError as e:
            ok = False
            print(f"  [FAIL] PW {pw:3d} µs -> {e}")
    return ok


def check_dt_table(dts):
    print("=" * 72)
    print(f"MRG dt regression table (absolute tol 1e-4, bounds -80/-20); "
          f"agreement required to {THR_TOL} V/m")
    print("=" * 72)
    waveforms, pws, t_ms, fs = load_ctms_waveforms()
    all_ok = True
    for dt in dts:
        cfg = _regression_config(dt)
        funcs, cols = build_waveform_funcs(waveforms, pws, t_ms, cfg)
        result = run_sd_curve(cfg, funcs, cols, fs)
        thr = result["sd_curve"]["thresholds_Vpm"]
        ref = REF_TABLE[dt]
        diffs = [abs(a - b) for a, b in zip(thr, ref["thr"])]
        row_ok = all(d <= THR_TOL for d in diffs)
        all_ok = all_ok and row_ok
        flag = "OK " if row_ok else "FAIL"
        print(f"  [{flag}] dt={dt}")
        for pw, got, exp, d in zip(cfg.target_pws_us, thr, ref["thr"], diffs):
            mark = "" if d <= THR_TOL else "   <-- exceeds tol"
            print(f"         PW {pw:3d}: got {got:.5f}  ref {exp:.5f}  |Δ|={d:.2e}{mark}")
        print(f"         SDTC got {result['sdtc_us']:.2f} µs (ref {ref['sdtc']}), "
              f"rheobase got {result['rheobase_Vpm']:.4f} V/m (ref {ref['rh']})")
    return all_ok


# ---------------------------------------------------------------------------
# Part 2: PENA production baseline
# ---------------------------------------------------------------------------

# Baseline of the run that produced the paper's model numbers (14 Oct 2026); the same
# values are in results/model/exp2_fingerprint_d3.66_dt0.5us/exp2_summary.json.
REF_PENA = {
    "thr": [260.96715927124023, 152.21060752868652, 121.97716951370239, 112.15532422065735],
    "sdtc_us": 284.4122573225924,
    "rheobase_Vpm": 22.847635472551822,
    "settled_vm_mV": -80.87275397957099,
    "initiation_nodes": [23, 23, 23, 23],   # 0-based; node 24 of 25 in Methods
}
# Geometry quoted in Methods ("Model architecture").
REF_PENA_GEOMETRY = {"n_sections": 265, "n_nodes": 25, "n_active_nodes": 23,
                     "delta_z": 370.55}
PENA_TOL = 1e-9   # the simulation is deterministic, so agreement should be exact


def check_pena_baseline():
    print("=" * 72)
    print("PENA production baseline (3.66 µm, dt=0.0005; the paper's settings)")
    print("=" * 72)
    cfg = SimConfig()
    ok = True

    fiber = build_axon_fiber(cfg)
    geom = {
        "n_sections": len(fiber.coordinates),
        "n_nodes": len(fiber),
        "n_active_nodes": sum(1 for node in fiber if "passive" not in node.name()),
        "delta_z": fiber.delta_z,
    }
    for k, exp in REF_PENA_GEOMETRY.items():
        agree = abs(geom[k] - exp) <= (0.01 if k == "delta_z" else 0)
        ok = ok and agree
        print(f"  [{'OK ' if agree else 'FAIL'}] {k:24s} expected {exp:>10} got {geom[k]:>12.6g}")

    waveforms, pws, t_ms, fs = load_ctms_waveforms()
    funcs, cols = build_waveform_funcs(waveforms, pws, t_ms, cfg)
    result = run_sd_curve(cfg, funcs, cols, fs)
    for pw, got, exp in zip(cfg.target_pws_us, result["sd_curve"]["thresholds_Vpm"],
                            REF_PENA["thr"]):
        agree = abs(got - exp) <= PENA_TOL
        ok = ok and agree
        print(f"  [{'OK ' if agree else 'FAIL'}] PW {pw:3d}: got {got:.9f}  ref {exp:.9f} V/m")
    for k in ("sdtc_us", "rheobase_Vpm", "settled_vm_mV"):
        agree = abs(result[k] - REF_PENA[k]) <= PENA_TOL
        ok = ok and agree
        print(f"  [{'OK ' if agree else 'FAIL'}] {k:24s} got {result[k]:.9f}  "
              f"ref {REF_PENA[k]:.9f}")
    agree = result["initiation_nodes"] == REF_PENA["initiation_nodes"]
    ok = ok and agree
    print(f"  [{'OK ' if agree else 'FAIL'}] initiation nodes {result['initiation_nodes']} "
          f"(ref {REF_PENA['initiation_nodes']})")
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true",
                    help="MRG refs + dt=0.002 row only, plus the PENA baseline")
    ap.add_argument("--table-only", action="store_true",
                    help="skip the (slow) MRG scalar + bracket checks; full dt table only")
    args = ap.parse_args()

    if args.table_only:
        ok_scalars = ok_bracket = True
    else:
        ok_scalars = check_reference_scalars()
        ok_bracket = check_default_bounds_bracket()
    dts = [0.002] if args.quick else [0.002, 0.001, 0.0005, 0.00025]
    ok_table = check_dt_table(dts)
    ok_pena = check_pena_baseline()

    print("=" * 72)
    print(f"SUMMARY: MRG scalars {'PASS' if ok_scalars else 'FAIL'} | "
          f"MRG bracket {'PASS' if ok_bracket else 'FAIL'} | "
          f"MRG dt table {'PASS' if ok_table else 'FAIL'} | "
          f"PENA baseline {'PASS' if ok_pena else 'FAIL'}")
    print("=" * 72)
    sys.exit(0 if (ok_scalars and ok_bracket and ok_table and ok_pena) else 1)


if __name__ == "__main__":
    main()
