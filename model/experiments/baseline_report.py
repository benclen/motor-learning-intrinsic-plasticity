"""Baseline report: every baseline number quoted in the model Methods paragraph.

Paper items: Methods, "Computational modelling" — the built geometry (265 compartments,
8.89 mm, node-to-node 370.6 µm, section lengths, axon/node diameters, g-ratio 0.546,
33 lamellae), the nodal/internodal biophysics, the settled resting state (−80.87 mV at
the centre node, −80.78 mV at the initiation node, drift 6.6e-5 mV), the initiation node
(24 of 25), the share of nodal resting conductance per channel (leak 60%, slow K 36%,
NaT window 4.0%, NaP 0.6%) and the fibre length at the diameter-sweep ends (3.2 and
14.0 mm).

Inputs:  data/resources/ctms_wvfrm_2025.mat (for the initiation-node threshold search)
Outputs: results/model/baseline_report_d3.66.txt (the same text is printed)
Run time: a few minutes.

Usage (from model/):
  .venv/Scripts/python.exe experiments/baseline_report.py
"""

import sys
import argparse
from collections import Counter
from dataclasses import replace
from pathlib import Path

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

try:
    from axon_sdtc import (
        RESULTS_DIR, SimConfig, WAVEFORM_PATH, align_v_rest_and_check, axon_diameter,
        baseline_initiation_node, build_axon_fiber, build_waveform_funcs,
        load_ctms_waveforms,
    )
except ModuleNotFoundError:  # pragma: no cover
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from axon_sdtc import (
        RESULTS_DIR, SimConfig, WAVEFORM_PATH, align_v_rest_and_check, axon_diameter,
        baseline_initiation_node, build_axon_fiber, build_waveform_funcs,
        load_ctms_waveforms,
    )
from pyfibers.models.mrg import fiber_parameters_all

# The diameter-sweep grid comes from exp1, so the reported sweep ends always match it.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from exp1_parameter_sensitivity import _diameter_grid  # noqa: E402


def _kind(sec):
    name = sec.name().lower()
    for k in ("mysa", "flut", "stin"):
        if k in name:
            return k.upper()
    return "node"


def nodal_shares(seg):
    """Resting conductance per nodal channel (S/cm²) and share of the total."""
    mech = seg.axnode_myel
    g = {
        "leak": mech.gl,
        "slow K": mech.gkbar * seg.s_axnode_myel,
        "NaT window": mech.gnabar * seg.m_axnode_myel ** 3 * seg.h_axnode_myel,
        "NaP": mech.gnapbar * seg.mp_axnode_myel ** 3,
    }
    tot = sum(g.values())
    return {k: (v, v / tot) for k, v in g.items()}


def main():
    ap = argparse.ArgumentParser(description="Baseline Methods numbers for the model fibre")
    ap.add_argument("--diameter", type=float, default=SimConfig().diameter,
                    help="Fibre diameter, µm (default 3.66)")
    ap.add_argument("--dt", type=float, default=0.0005)
    args = ap.parse_args()

    cfg = replace(SimConfig(), diameter=args.diameter, dt=args.dt)
    params = {k: f(cfg.diameter) for k, f in fiber_parameters_all[cfg.fiber_model].items()}

    # Every line of the report is printed and kept, then saved to results/model/.
    lines = []

    def report(text=""):
        print(text)
        lines.append(text)

    # --- geometry --------------------------------------------------------
    fiber = build_axon_fiber(cfg)
    secs = list(fiber.sections)
    kinds = Counter(_kind(s) for s in secs)
    lengths = {}
    for s in secs:
        lengths.setdefault(_kind(s), round(s.L, 4))
    total_len = sum(s.L for s in secs)
    a = axon_diameter(cfg.fiber_model, cfg.diameter)

    report(f"=== {cfg.fiber_model}, fibre diameter {cfg.diameter:g} µm ===")
    report(f"axon diameter (internodal)  {a:.4f} µm   g-ratio {a / cfg.diameter:.4f}")
    report(f"node diameter               {params['node_diam']:.4f} µm")
    report(f"lamellae (nl)               {params['nl']}")
    report(f"node-to-node (delta_z)      {params['delta_z']:.2f} µm")
    report(f"sections                    {len(secs)}  {dict(kinds)}  "
           f"(nseg total {sum(s.nseg for s in secs)})")
    report(f"total length                {total_len / 1000:.4f} mm")
    report("section lengths (µm)        " +
           ", ".join(f"{k} {v:g}" for k, v in lengths.items()))
    stin = next(s for s in secs if _kind(s) == "STIN")
    mysa = next(s for s in secs if _kind(s) == "MYSA")
    flut = next(s for s in secs if _kind(s) == "FLUT")
    node = fiber[len(fiber) // 2]
    report(f"node: diam {node.diam:.4f}, cm {node.cm:g}, Ra {node.Ra:g} Ω·cm, "
           f"gnabar {node(0.5).axnode_myel.gnabar:.6g}, gnapbar {node(0.5).axnode_myel.gnapbar:.6g}, "
           f"gkbar {node(0.5).axnode_myel.gkbar:.6g}, gl {node(0.5).axnode_myel.gl:.6g}, "
           f"ena {node(0.5).axnode_myel.ena:g}, ek {node(0.5).axnode_myel.ek:g}, "
           f"el {node(0.5).axnode_myel.el:g}")
    for nm, s in (("MYSA", mysa), ("FLUT", flut), ("STIN", stin)):
        seg = s(0.5)
        report(f"{nm}: diam {s.diam:.4f}, g_pas {seg.g_pas:.4g}, e_pas {seg.e_pas:g}, "
               f"xg {s.xg[0]:.4g}, xc {s.xc[0]:.4g}")
    n_passive = sum(1 for i in range(len(fiber))
                    if not hasattr(fiber[i](0.5), "axnode_myel"))
    report(f"nodes {len(fiber)}, passive (no axnode_myel) {n_passive}, "
           f"active {len(fiber) - n_passive}")

    # --- initiation node (measured, 30 µs) --------------------------------
    waveforms, pulse_widths, t_ms, fs = load_ctms_waveforms(WAVEFORM_PATH)
    funcs, _ = build_waveform_funcs(waveforms, pulse_widths, t_ms, cfg)
    init = baseline_initiation_node(cfg, funcs[30])

    # --- settled resting state -------------------------------------------
    fiber = build_axon_fiber(cfg)
    stab = align_v_rest_and_check(fiber, cfg)
    centre = len(fiber) // 2
    report(f"initiation node index {init} (0-based; 1-based {init + 1} of {len(fiber)})")
    report(f"settled Vm centre node      {stab.settled_vm_mV:.4f} mV")
    report(f"Vm initiation node (after +5 ms) {fiber[init](0.5).v:.4f} mV")
    report(f"drift over 5 ms             {stab.drift_mV:.3e} mV   stable {stab.stable}")
    for lbl, idx in (("centre", centre), ("initiation", init)):
        sh = nodal_shares(fiber[idx](0.5))
        report(f"resting conductance shares ({lbl}): " + ", ".join(
            f"{k} {v:.3e} S/cm² ({100 * f:.2f}%)" for k, (v, f) in sh.items()))

    # --- fibre length at the ends of exp1's diameter sweep ----------------
    sweep_diameters = _diameter_grid(cfg)
    for d in (sweep_diameters[0], sweep_diameters[-1]):
        dz = fiber_parameters_all[cfg.fiber_model]["delta_z"](d)
        f = build_axon_fiber(replace(cfg, diameter=d))
        length_mm = sum(s.L for s in f.sections) / 1000
        report(f"sweep end {d:g} µm fibre: axon {axon_diameter(cfg.fiber_model, d):.4f} µm, "
               f"delta_z {dz:.1f} µm, length {length_mm:.3f} mm")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out = RESULTS_DIR / f"baseline_report_d{cfg.diameter:g}.txt"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nSaved: {out}")


if __name__ == "__main__":
    main()
