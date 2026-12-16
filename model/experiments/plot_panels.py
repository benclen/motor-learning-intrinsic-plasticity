"""Fig 5 panels: the exp1 sweeps (a–e) and the exp2 fingerprint (f).

Paper items: Fig 5a–f.

Inputs:  results/model/exp1_sensitivity_d3.66_dt0.5us/   (exp1_parameter_sensitivity.py)
         results/model/exp2_fingerprint_d3.66_dt0.5us/exp2_summary.json   (exp2_fingerprint.py)
Outputs: results/figures/fig5a.pdf ... fig5f.pdf, one per panel, plus
         results/figures/fig5_combined.pdf (all six on the paper's 180 x 125 mm layout).
         With --png, a 600 dpi PNG of each as well.

Each sweep becomes one standalone 6 x 6 cm panel showing **% change from baseline** for
SDTC (solid) and rheobase (dashed) on shared axes, in the mechanism's colour. No titles,
no legends — identity comes from the colour key / caption. Panel order follows the
paper: a gNaT, b gNaP, c gK, d Vm, e diameter, f fingerprint. Like the other figure
scripts, this only loads saved results and draws.

Usage (from model/):
  .venv/Scripts/python.exe experiments/plot_panels.py
  .venv/Scripts/python.exe experiments/plot_panels.py --png --outdir <dir>
"""

import sys
import json
import argparse
from pathlib import Path

try:
    sys.stdout.reconfigure(encoding="utf-8")
except Exception:
    pass

import numpy as np

try:
    from axon_sdtc import FIGURES_DIR, SimConfig, results_dir
except ModuleNotFoundError:  # pragma: no cover
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
    from axon_sdtc import FIGURES_DIR, SimConfig, results_dir

# ---------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------
CM = 1.0 / 2.54
MM = 0.1 / 2.54
PANEL_CM = 6.0
FIGSIZE = (PANEL_CM * CM, PANEL_CM * CM)
AX_RECT_DR = [0.255, 0.20, 0.705, 0.76]     # dose-response panels
AX_RECT_FP = [0.235, 0.185, 0.725, 0.775]   # fingerprint bar

LINE_W = 1.0
AXIS_W = 0.5
MARKER_SZ = 2.2

# Combined figure: 180 x 125 mm, 2 rows x 3 cols (matches fig5.svg).
COMBINED_MM = (180.0, 125.0)
COL_X_MM = (0.0, 60.0, 120.0)
ROW_Y_MM = (3.5, 64.0)      # from the top; row 0 is inset to clear the 'a' label
CELL_MM = (60.0, 61.0)

# One colour per mechanism, used in every panel and in the fingerprint bars.
MECHANISM_INFO = {
    "nap":      {"color": "#d38654", "short": "NaP"},
    "nat":      {"color": "#df7e66", "short": "NaT"},
    "k":        {"color": "#c18f48", "short": "K$^+$"},
    "depol":    {"color": "#ac9844", "short": "V$_m$"},
    "diameter": {"color": "#939f4a", "short": "Diam"},
}

# Sweep geometry: baseline x, x-axis scale/label. Mirrors exp1's SWEEPS.
SWEEP_AXES = {
    "nap":      {"baseline_label": "NaP_1.000x", "baseline_x": 1.0,
                 "log": True, "xlabel": "Scaling factor"},
    # nat spans only ±15% of baseline, so it is a LINEAR sweep and gets a linear axis
    # (mirrors exp1's SWEEPS["nat"]["x_log"] = False).
    "nat":      {"baseline_label": "NaT_1.000x", "baseline_x": 1.0,
                 "log": False, "xlabel": "Scaling factor"},
    "k":        {"baseline_label": "K_1.000x", "baseline_x": 1.0,
                 "log": True, "xlabel": "Scaling factor"},
    "depol":    {"baseline_label": "dVm_+0.0", "baseline_x": 0.0,
                 "log": False, "xlabel": "$\\Delta$V$_m$ (mV)"},
    # The diameter baseline label/x depend on the base diameter; they are OVERWRITTEN
    # at runtime by set_diameter_baseline() and use_axon_axis() from the data.
    "diameter": {"baseline_label": "d_3.66um", "baseline_x": 3.66,
                 "log": False, "xlabel": "Diameter (µm)"},
}


def detect_base_diameter(loaded):
    """Base diameter (µm) read from the data, or None.

    The non-diameter sweeps (nap/nat/k/depol) hold ``config.diameter`` fixed at the
    base value, so any of their conditions reports it. The diameter sweep itself
    varies it and cannot be used. Lets the diameter panel self-configure without a
    CLI flag.
    """
    for sweep in ("nap", "nat", "k", "depol"):
        for r in loaded.get(sweep, []):
            cfg = r.get("config") or {}
            if "diameter" in cfg:
                return float(cfg["diameter"])
    return None


def set_diameter_baseline(base_diameter):
    """Point SWEEP_AXES['diameter'] at the actual base diameter's baseline label."""
    SWEEP_AXES["diameter"]["baseline_label"] = f"d_{base_diameter:g}um"
    SWEEP_AXES["diameter"]["baseline_x"] = float(base_diameter)


# The diameter panel is plotted against *internodal axon* diameter rather than fibre
# diameter (mirrors exp1's _DIAMETER_AXON_SPAN). The x label stays "Diameter (µm)" —
# the caption already says "axon diameter".

def use_axon_axis(loaded):
    """Re-point the diameter panel's x at each condition's recorded axon diameter.

    Only when every condition carries ``axon_diameter`` (exp1 writes it); results
    without it are left on the fibre-diameter axis, loudly.
    """
    res = loaded.get("diameter")
    if not res:
        return
    if any(r.get("axon_diameter") is None for r in res):
        print("  (diameter results lack axon_diameter; panel e stays on FIBRE diameter)")
        return
    label = SWEEP_AXES["diameter"]["baseline_label"]
    for r in res:
        r["sweep_x"] = float(r["axon_diameter"])
        if r["label"] == label:
            SWEEP_AXES["diameter"]["baseline_x"] = r["sweep_x"]
    res.sort(key=lambda r: r["sweep_x"])
    # Half-micron ticks so the 1 µm end and the baseline are both labelled.
    lo, hi = res[0]["sweep_x"], res[-1]["sweep_x"]
    SWEEP_AXES["diameter"]["xticks"] = [
        t for t in np.arange(0.5, 10.01, 0.5) if lo - 1e-3 <= t <= hi + 1e-3]
    print(f"  diameter panel on AXON diameter: "
          f"{res[0]['sweep_x']:.3f}–{res[-1]['sweep_x']:.3f} µm")

# Panel order in the combined figure (fig5.pdf convention).
COMBINED_ORDER = ["nat", "nap", "k", "depol", "diameter", "fingerprint"]

# Per-panel symmetric y-limit override (% change). Absent = autoscale that panel to
# its own data.
#
# The exp1 ranges are chosen per mechanism to produce comparable excursions, so
# nap/nat/k/depol share one limit and the reader is directed to the differing x-spans.
# 18% covers the measured extremes of all four at the 3.66 µm fibre: nat ΔRh +16.0% at
# 0.85x (the largest), k +13.9%, depol +13.7%, nap 9.2%. Re-check it if any of those
# ranges is widened. Diameter is deliberately left autoscaled: the gulf between its ΔSDTC
# (-24.6..+11.5%) and its ΔRh (+226..-45%) is itself a result (the caption says so).
PANEL_YLIM = {"nap": 18, "nat": 18, "k": 18, "depol": 18}

# SDTC fit upper bound (see exp1_parameter_sensitivity._SDTC_FIT_BOUND_US): a fit
# that reaches it, or a near-zero rheobase, means tau is unidentifiable.
_SDTC_FIT_BOUND_US = 100000.0


def _apply_style():
    import matplotlib as mpl
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.linewidth": AXIS_W,
        "xtick.major.width": AXIS_W,
        "ytick.major.width": AXIS_W,
        "xtick.major.size": 2.0,
        "ytick.major.size": 2.0,
        "axes.labelsize": 7,
        "xtick.labelsize": 6,
        "ytick.labelsize": 6,
        "font.size": 6,
        "axes.unicode_minus": False,
    })


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

def is_degenerate_fit(r):
    return (r["sdtc_us"] >= 0.9 * _SDTC_FIT_BOUND_US) or (r["rheobase_Vpm"] <= 0.02)


def load_sweep(results_root, sweep):
    """Return the sweep's condition dicts sorted by x, or [] if absent."""
    d = Path(results_root) / sweep
    if not d.exists():
        return []
    out = []
    for cond_dir in sorted(d.iterdir()):
        fp = cond_dir / "experiment_results.json"
        if fp.exists():
            with open(fp, encoding="utf-8") as f:
                out.append(json.load(f))
    return sorted(out, key=lambda r: r["sweep_x"])


def sweep_changes(results, baseline_label):
    """(x, dSDTC%, dRh%) for plottable points: baseline-relative, common axis only.

    Drops points flagged ``exclude_common_axis`` (the NaP 0x reference) and
    degenerate SDTC fits (unidentifiable tau, e.g. NaT 1.516x).
    """
    bl = next((r for r in results if r["label"] == baseline_label), None)
    if bl is None:
        return None
    x, d_sdtc, d_rh = [], [], []
    for r in results:
        if r.get("exclude_common_axis") or is_degenerate_fit(r):
            continue
        x.append(r["sweep_x"])
        d_sdtc.append((r["sdtc_us"] - bl["sdtc_us"]) / bl["sdtc_us"] * 100)
        d_rh.append((r["rheobase_Vpm"] - bl["rheobase_Vpm"]) / bl["rheobase_Vpm"] * 100)
    order = np.argsort(x)
    return (np.asarray(x)[order], np.asarray(d_sdtc)[order], np.asarray(d_rh)[order])


def dropped_above(results, baseline_label):
    """Smallest x that is present in the sweep spec but not plottable, else None.

    Used to shade the region a sweep cannot reach (gNaT runaway / degenerate fit).
    """
    bad = [r["sweep_x"] for r in results
           if is_degenerate_fit(r) and not r.get("exclude_common_axis")]
    return min(bad) if bad else None


# ---------------------------------------------------------------------------
# Dose-response panel
# ---------------------------------------------------------------------------

def draw_dose_response(ax, sweep, results, ylim=None):
    """Draw one sweep onto ``ax``: SDTC solid, rheobase dashed, same colour."""
    from matplotlib.ticker import MaxNLocator

    spec = SWEEP_AXES[sweep]
    color = MECHANISM_INFO[sweep]["color"]
    changes = sweep_changes(results, spec["baseline_label"])
    if changes is None:
        raise RuntimeError(f"no baseline ({spec['baseline_label']}) in sweep {sweep!r}")
    x, d_sdtc, d_rh = changes

    ax.axhline(0, color="black", linewidth=AXIS_W, zorder=1)
    ax.axvline(spec["baseline_x"], color="grey", linewidth=AXIS_W,
               linestyle=":", alpha=0.7, zorder=1)
    ax.plot(x, d_sdtc, color=color, linewidth=LINE_W, linestyle="-",
            marker="o", markersize=MARKER_SZ, zorder=3)     # SDTC
    ax.plot(x, d_rh, color=color, linewidth=LINE_W, linestyle="--",
            marker="o", markersize=MARKER_SZ, zorder=3)     # rheobase

    if spec["log"]:
        ax.set_xscale("log")
        # BOTH ends follow the data. Each conductance now has its own range (nap
        # 0.25–4.0×, k 0.5–2.0×) rather than a shared 0.5–2.0× frame, so a fixed lower
        # limit would clip nap's bottom arm. Ticks are the octave marks inside the span.
        xmin = float(np.min(x)) if len(x) else 0.5
        xmax = float(np.max(x)) if len(x) else 2.0
        ticks = [t for t in (0.25, 0.5, 1.0, 2.0, 4.0)
                 if xmin / 1.02 <= t <= xmax * 1.02]
        ax.set_xticks(ticks)
        ax.set_xticklabels([f"{t:g}x" for t in ticks])
        ax.set_xlim(xmin / 1.06, xmax * 1.06)
        ax.minorticks_off()

    if ylim is None:
        ylim = PANEL_YLIM.get(sweep)
    span = ylim if ylim is not None else max(
        float(np.max(np.abs(np.concatenate([d_sdtc, d_rh])))) * 1.15, 1.0)
    ax.set_ylim(-span, span)

    # Region with no stable resting state / unidentifiable fit (gNaT above 1.5x).
    x_drop = dropped_above(results, spec["baseline_label"])
    if x_drop is not None:
        ax.axvspan(x_drop, ax.get_xlim()[1], color="grey", alpha=0.10,
                   linewidth=0, zorder=0)

    ax.set_xlabel(spec["xlabel"])
    ax.set_ylabel("% change from baseline")
    ax.xaxis.set_major_locator(MaxNLocator(4)) if not spec["log"] else None
    if spec.get("xticks") is not None:
        ax.set_xticks(spec["xticks"])
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


# ---------------------------------------------------------------------------
# Fingerprint (exp2) panel
# ---------------------------------------------------------------------------

def draw_fingerprint(ax, summary):
    """ΔSDTC per mechanism at the matched ΔRh, sorted descending.

    Bars in mechanism colour, observed ΔSDTC as a grey dashed reference line.
    """
    observed = summary["observed"]["d_sdtc_pct"]   # +5.3, from model_targets.json
    entries = sorted(summary["results"], key=lambda e: e["d_sdtc_pct"], reverse=True)

    shorts = [MECHANISM_INFO.get(e["mechanism"], {}).get("short", e["mechanism"])
              for e in entries]
    vals = [e["d_sdtc_pct"] for e in entries]
    conv = [e.get("converged", True) for e in entries]
    colors = [MECHANISM_INFO.get(e["mechanism"], {}).get("color", "#888888")
              for e in entries]

    for i, (v, c, cv) in enumerate(zip(vals, colors, conv)):
        ax.bar(i, v, width=0.7, color=c, alpha=0.9 if cv else 0.4,
               hatch=None if cv else "///", edgecolor=c, linewidth=AXIS_W, zorder=3)

    ax.axhline(0, color="black", linewidth=AXIS_W, zorder=1)
    ax.axhline(observed, color="grey", linewidth=0.8, linestyle="--", zorder=2)
    ax.text(len(entries) - 0.4, observed, f"obs +{observed:.1f}%",
            fontsize=6, ha="right", va="bottom", color="#555555")

    top = max(vals + [observed])
    bot = min(vals + [0.0])
    pad = 0.03 * (top - bot)
    for i, (v, cv) in enumerate(zip(vals, conv)):
        ax.text(i, v + (pad if v >= 0 else -pad),
                f"{v:+.1f}" + ("" if cv else "*"),
                ha="center", va="bottom" if v >= 0 else "top", fontsize=6)

    ax.set_xticks(range(len(entries)))
    ax.set_xticklabels([s + ("" if cv else "*") for s, cv in zip(shorts, conv)])
    ax.set_ylabel("$\\Delta$SDTC (%)")
    bottom_pad = 6 * pad if bot < 0 else 0.0
    ax.set_ylim(bot - bottom_pad, top + 8 * pad)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)



# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def panel_stem(name):
    """File stem for a panel, by its letter in the paper: 'nat' -> 'fig5a', ..."""
    return f"fig5{chr(ord('a') + COMBINED_ORDER.index(name))}"


def _save(fig, out_dir, stem, png=False):
    """Write PDF (and a 600 dpi PNG if ``png``); a locked PDF is reported, not fatal."""
    import matplotlib.pyplot as plt
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if png:
        fig.savefig(out_dir / f"{stem}.png", dpi=600)
    try:
        fig.savefig(out_dir / f"{stem}.pdf")
    except PermissionError:
        print(f"  (PDF locked, skipped: {stem}.pdf)")
    plt.close(fig)
    print(f"  Saved: {out_dir / stem}.{'{pdf,png}' if png else 'pdf'}")


def emit_standalone_panels(loaded, summary, out_dir, png=False):
    import matplotlib.pyplot as plt

    for sweep, results in loaded.items():
        fig = plt.figure(figsize=FIGSIZE)
        ax = fig.add_axes(AX_RECT_DR)
        draw_dose_response(ax, sweep, results)
        _save(fig, out_dir, panel_stem(sweep), png)

    if summary is not None:
        fig = plt.figure(figsize=FIGSIZE)
        ax = fig.add_axes(AX_RECT_FP)
        draw_fingerprint(ax, summary)
        _save(fig, out_dir, panel_stem("fingerprint"), png)


def emit_combined(loaded, summary, out_dir, stem="fig5_combined", png=False):
    """2x3 paneled figure at fig5.pdf's geometry (180 x 125 mm)."""
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(COMBINED_MM[0] * MM, COMBINED_MM[1] * MM))

    def cell_rect(index, rect):
        """Place a panel-local axes rectangle into cell ``index`` of the 2x3 grid."""
        row, col = divmod(index, 3)
        x0_mm = COL_X_MM[col] + rect[0] * CELL_MM[0]
        # figure y is measured from the bottom; ROW_Y_MM from the top.
        y0_mm = (COMBINED_MM[1] - ROW_Y_MM[row] - CELL_MM[1]) + rect[1] * CELL_MM[1]
        return [x0_mm / COMBINED_MM[0], y0_mm / COMBINED_MM[1],
                rect[2] * CELL_MM[0] / COMBINED_MM[0],
                rect[3] * CELL_MM[1] / COMBINED_MM[1]]

    for i, name in enumerate(COMBINED_ORDER):
        if name == "fingerprint":
            if summary is None:
                continue
            ax = fig.add_axes(cell_rect(i, AX_RECT_FP))
            draw_fingerprint(ax, summary)
        else:
            if name not in loaded:
                continue
            ax = fig.add_axes(cell_rect(i, AX_RECT_DR))
            draw_dose_response(ax, name, loaded[name])
        ax.text(-0.28, 1.03, chr(ord("a") + i), transform=ax.transAxes,
                fontsize=8, fontweight="bold", va="bottom", ha="left")

    _save(fig, out_dir, stem, png)


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def main():
    cfg = SimConfig()   # the production run: 3.66 µm, dt 0.5 µs
    parser = argparse.ArgumentParser(description="Fig 5 panels from exp1 + exp2")
    parser.add_argument("--results", default=None,
                        help="exp1 results directory "
                             "(default results/model/exp1_sensitivity_d3.66_dt0.5us)")
    parser.add_argument("--exp2", default=None,
                        help="exp2 fingerprint summary JSON (default "
                             "results/model/exp2_fingerprint_d3.66_dt0.5us/exp2_summary.json)")
    parser.add_argument("--outdir", default=None,
                        help="output directory for the panels (default results/figures)")
    parser.add_argument("--png", action="store_true",
                        help="also write a 600 dpi PNG of every panel")
    args = parser.parse_args()

    results = Path(args.results) if args.results else results_dir(cfg, "exp1_sensitivity")
    exp2 = Path(args.exp2) if args.exp2 else (
        results_dir(cfg, "exp2_fingerprint") / "exp2_summary.json")
    outdir = Path(args.outdir) if args.outdir else FIGURES_DIR

    _apply_style()

    loaded = {}
    for sweep in SWEEP_AXES:
        res = load_sweep(results, sweep)
        if res:
            loaded[sweep] = res
        else:
            print(f"  (no data for sweep {sweep!r} in {results})")

    # Point the diameter panel at this run's actual base diameter, read from the data.
    detected = detect_base_diameter(loaded)
    set_diameter_baseline(detected if detected is not None else cfg.diameter)
    use_axon_axis(loaded)

    summary = None
    if Path(exp2).exists():
        with open(exp2, encoding="utf-8") as f:
            summary = json.load(f)
    else:
        print(f"  (no exp2 summary at {exp2}; fingerprint panel skipped)")

    print(f"Base diameter {detected if detected is not None else cfg.diameter:g} µm")
    print("Standalone panels:")
    emit_standalone_panels(loaded, summary, outdir, args.png)
    print("Combined figure:")
    emit_combined(loaded, summary, outdir, png=args.png)
    print(f"\nAll panels written to: {outdir}")


if __name__ == "__main__":
    main()
