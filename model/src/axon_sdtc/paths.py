"""Where the model reads its inputs and writes its outputs.

Everything is located relative to the project root (the folder that holds ``data/``,
``results/``, ``code/`` and ``model/``), so nothing depends on where the project sits
on disk. This needs the package installed *editable* (``pip install -e model``, see
model/README.md), so that ``__file__`` points inside ``model/src/axon_sdtc/``.

Inputs (both produced elsewhere in this project):
  WAVEFORM_PATH   the measured cTMS waveform record, data/resources/ctms_wvfrm_2025.mat
                  (the same file the TMS analysis uses)
  TARGETS_PATH    the observed ΔRh / ΔSDTC targets, results/tms/stats/model_targets.json
                  (written by code/tms/analysis/model_targets.m)

Outputs:
  RESULTS_DIR     results/model/        exp1 sweeps, exp2 summary, baseline report
  FIGURES_DIR     results/figures/      Fig 5 panels (fig5a.pdf ... fig5f.pdf)
"""

from __future__ import annotations

from pathlib import Path

# model/src/axon_sdtc/paths.py -> parents[3] is the project root.
PROJECT_ROOT = Path(__file__).resolve().parents[3]

WAVEFORM_PATH = PROJECT_ROOT / "data" / "resources" / "ctms_wvfrm_2025.mat"
TARGETS_PATH = PROJECT_ROOT / "results" / "tms" / "stats" / "model_targets.json"

RESULTS_DIR = PROJECT_ROOT / "results" / "model"
FIGURES_DIR = PROJECT_ROOT / "results" / "figures"


def run_tag(cfg) -> str:
    """``'d{diameter}_dt{dt_us:g}us'`` — the per-run tag.

    ``dt`` is stored in ms on the config; the tag reports it in µs (``dt`` 0.0005 ms
    -> ``dt0.5us``). A development run at another dt therefore never lands in the
    production directory.
    """
    dt_us = cfg.dt * 1000.0
    return f"d{cfg.diameter}_dt{dt_us:g}us"


def results_dir(cfg, exp_name: str) -> Path:
    """``results/model/{exp_name}_{run_tag(cfg)}``, e.g. ``exp1_sensitivity_d3.66_dt0.5us``."""
    return RESULTS_DIR / f"{exp_name}_{run_tag(cfg)}"


def project_relative(path) -> str:
    """``path`` relative to the project root, with forward slashes, for recording in
    output files (so they never contain a machine-specific absolute path). A path
    outside the project is returned as it is."""
    path = Path(path).resolve()
    try:
        return path.relative_to(PROJECT_ROOT).as_posix()
    except ValueError:
        return path.as_posix()
