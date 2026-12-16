# Axon model (Fig. 5)

A myelinated axon model used to test which membrane changes reproduce the observed
increase in SDTC and decrease in rheobase. It is the small-calibre MRG refit of Peña,
Pelot and Grill (the `PENA` model of the open-source
[PyFibers](https://pypi.org/project/pyfibers/) package), with a 3.66 µm fibre (2.0 µm internodal axon
diameter). The model is driven by the measured cTMS waveforms in a uniform field along
the axon. The Methods section "Computational modelling" describes it in full.

The code here is the authors' own analysis, written for this paper. It uses PyFibers
0.8.5 and NEURON 9.0.1 as libraries to build and simulate the fibre.

## What produces what

| Script (`experiments/`) | Paper item | Output |
|---|---|---|
| `check_regression.py` | none: run it first to check the model code reproduces reference values | printed PASS/FAIL |
| `baseline_report.py` | Methods: geometry, resting state, conductance shares, initiation node | `results/model/baseline_report_d3.66.txt` |
| `exp1_parameter_sensitivity.py` | Fig 5a–e; Methods sweep ranges | `results/model/exp1_sensitivity_d3.66_dt0.5us/` |
| `exp2_fingerprint.py` | Fig 5f; the model numbers in Results (ΔSDTC at matched ΔRh, resting-potential shifts) | `results/model/exp2_fingerprint_d3.66_dt0.5us/exp2_summary.json` |
| `plot_panels.py` | Fig 5a–f panels | `results/figures/fig5a.pdf` … `fig5f.pdf`, `fig5_combined.pdf` |

Paths above are relative to the project root. The model reads two files that other
parts of the project produce:

- the cTMS waveform record, `data/resources/ctms_wvfrm_2025.mat`, the same file the TMS
  analysis uses
- the observed targets, `results/tms/stats/model_targets.json`, written by
  `code/tms/analysis/model_targets.m` (median ΔRh −4.86%, ΔSDTC +5.26% in the trained
  muscle). `exp2_fingerprint.py` rounds them to one decimal place (−4.9% / +5.3%), the
  values quoted in the paper.

`src/axon_sdtc/` holds the shared machinery that every script imports:

| File | Contents |
|---|---|
| `config.py` | `SimConfig`, every numerical setting; the defaults are the paper's settings |
| `core.py` | waveform loading, fibre building, resting-state check, threshold search |
| `sdtc_fitting.py` | SDTC/rheobase fit: the leaky-integrator membrane model applied to the experimental data |
| `paths.py` | where inputs are read from and outputs written to |

## Running order

From this folder (`model/`):

```
.venv\Scripts\python.exe experiments\check_regression.py
.venv\Scripts\python.exe experiments\baseline_report.py
.venv\Scripts\python.exe experiments\exp1_parameter_sensitivity.py
.venv\Scripts\python.exe experiments\exp2_fingerprint.py
.venv\Scripts\python.exe experiments\plot_panels.py
```

`exp2_fingerprint.py` takes its starting brackets from exp1's results, so exp1 must run
first. On a 6-core laptop, exp1 takes about 1.5–2 h and exp2 about 30 min.
`check_regression.py` takes about 25 min (`--quick` about 10 min), and
`baseline_report.py` a few minutes. exp1 skips conditions
that are already on disk, so to regenerate it, delete
`results/model/exp1_sensitivity_d3.66_dt0.5us/` first. The NEURON simulations are
deterministic: a re-run reproduces every value exactly.

## Environment (Windows)

NEURON is a system prerequisite: `neuron==9.0.1` has no Windows wheel on PyPI.

1. Install **NEURON 9.0.1** with the official Windows installer. It installs to
   `C:\Users\<you>\nrn` and sets a user `PYTHONPATH` to `…\nrn\lib\python`, which every
   Python on the account picks up.
2. Create the venv with [uv](https://docs.astral.sh/uv/) and Python 3.12. Install the
   pinned packages **without dependencies**, so that pip never tries (and fails) to
   fetch NEURON from PyPI. Then install this package in editable mode:
   ```
   uv venv .venv --python 3.12
   uv pip install --python .venv\Scripts\python.exe --no-deps -r requirements.txt
   uv pip install --python .venv\Scripts\python.exe --no-deps -e .
   ```
   The editable install is required: `paths.py` finds the project's `data/` and
   `results/` folders relative to the package's own location.
3. Compile PyFibers' NEURON mechanisms once (writes `nrnmech.dll` into the installed
   `pyfibers/MOD/`):
   ```
   .venv\Scripts\pyfibers_compile.exe
   ```
4. Check it:
   ```
   .venv\Scripts\python.exe -c "import neuron, axon_sdtc; print(neuron.__version__, neuron.__file__)"
   ```
   It should report `9.0.1` from a path under `…\nrn\…`, not under `.venv`.

Run scripts with `.venv\Scripts\python.exe` directly. Don't use plain `uv run`: it syncs
the venv first, which tries to install `neuron` from PyPI and fails.

`requirements.txt` lists the exact package versions the paper's results were produced
with. `pyproject.toml` declares the package and its direct dependencies.

## Notes on the code

- `check_regression.py` also builds a 10 µm fibre of the original MRG model. Its reference values
  were measured on that fibre when the code was first validated. It is the only place
  the MRG model is used.
