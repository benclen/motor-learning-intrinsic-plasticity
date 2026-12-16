# Intrinsic excitability and motor skill learning in human motor cortex: cTMS and behavioural data with analysis code

Analysis code for *Behavioural learning engages intrinsic plasticity in the human motor
cortex* (Clennell et al.). Preprint:
[doi:10.64898/2026.11.19.767269](https://doi.org/10.64898/2026.11.19.767269).

> This repository mirrors the code item of the archived deposit
> ([doi:10.18742/34922793](https://doi.org/10.18742/34922793)). The data are archived
> separately ([doi:10.18742/34807857](https://doi.org/10.18742/34807857)) and are not
> included here. The archived version is the citable record.

Participants practised a ballistic thumb-abduction task. Before and after training,
controllable-pulse TMS (cTMS) measured motor thresholds at four pulse widths in the
trained (APB) and an untrained (ADM) hand muscle. From these we estimated two indices of
intrinsic excitability, the strength–duration time constant (SDTC) and rheobase, as well
as MEP amplitude. This deposit contains the raw data, the MATLAB code that turns them
into every statistic, table and figure panel in the paper, and the Python axon model
behind Fig. 5.

## Two parts: data and code

The deposit is a collection of two items in the King's College London research data
repository (KORDS), because the data and the code have different licences. Both contain
this README.

| Item | Contents | Licence | DOI |
|---|---|---|---|
| Data and results | `data/`, `results/` | CC BY 4.0 | <https://doi.org/10.18742/34807857> |
| Analysis code | `code/`, `model/`, `LICENSE`, `THIRD_PARTY_LICENSES.txt` | MIT | <https://doi.org/10.18742/34922793> |
| Collection (both) | | | <https://doi.org/10.18742/c.8820267> |

The data and results can be used on their own: `results/` holds every statistic, table
and figure panel. To run the code, put both parts in one folder:

1. Clone this repository (or unzip the code item). This gives a folder
   `motor-learning-intrinsic-plasticity/`.
2. Download and unzip the data item, and move its `data/` and `results/` folders into
   that folder.

## Contents

```
data/            raw data (see "Data" below)                                 [data item]
results/         everything the code produces (see "Results" below)          [data item]
code/            MATLAB analysis code                                        [code item]
  config.m         every path and parameter, in one struct `cfg`
  run_all.m        runs the whole pipeline in order
  behaviour/       preprocessing/ and analysis/ for the thumb-abduction task
  tms/             preprocessing/ and analysis/ for the TMS-EMG data
  brain_behaviour/ correlations between the neurophysiological and behavioural changes
  figures/         one script per paper figure, plus si_tables.m
  helpers/         shared functions, in packages (+plots, +stats, +utils) plus external/
model/           Python axon model for Fig. 5 (own README)                   [code item]
LICENSE          MIT licence for the code                                    [code item]
THIRD_PARTY_LICENSES.txt  licences of the two third-party pieces of code    [code item]
```

## Requirements

- **MATLAB** R2024a or later, with the Optimization, Signal Processing, Statistics and
  Machine Learning, and Curve Fitting toolboxes. The paper's analyses were run in
  R2024a. This copy of the code reproduces them exactly.
- **Python, for the model only:** see [`model/README.md`](model/README.md) (Python 3.12,
  NEURON 9.0.1, PyFibers 0.8.5).

## How to run

In MATLAB:

```matlab
cd code
run_all
```

`run_all.m` runs every stage in order and takes about 45 minutes on a laptop. Most of
that is TMS preprocessing (about 35 minutes), which reads every raw trial file. Each
stage can be switched off at the top of `run_all.m` to reuse its saved outputs.

Every script can also be run on its own, after `config`. Each one loads its inputs from
`results/` and saves its outputs there, and its variables stay in the workspace for
inspection:

```matlab
cd code
config
mep_stats
```

The stages, in the order `run_all` runs them:

| Stage | Scripts | Main outputs |
|---|---|---|
| 1. Behaviour preprocessing (`code/behaviour/preprocessing/`) | `extract_peaks`, `epoch_trials`, `compute_change_scores` | trial peaks, 20-trial epochs, per-participant change scores, the non-learner list |
| 2. Behaviour analysis (`code/behaviour/analysis/`) | `training_stats`, `retention_stats`, `learning_rate_stats`, `behaviour_correlations` | statistics for Fig. 2 and the behavioural Results |
| 3. TMS preprocessing (`code/tms/preprocessing/`) | `extract_meps`, `fit_io_curves`, `fit_strength_duration` | MEP amplitudes, input–output curve fits and RMT, SDTC and rheobase |
| 4. TMS analysis (`code/tms/analysis/`) | `sdtc_rheobase_stats`, `mep_stats`, `rmt_stats`, `sdtc_rheobase_relationship`, `criterion_sensitivity`, `model_targets` | statistics for Fig. 3, Extended Data Figs 1–2, Supp. Fig. S1; the observed targets for the model |
| 5. Brain–behaviour (`code/brain_behaviour/`) | `build_dataset`, `learning_rate_correlations`, `retention_correlations`, `intrinsic_vs_mep` | correlations for Fig. 4 and Extended Data Figs 3–4 |
| 6. Figures and SI tables (`code/figures/`) | `fig1_methods` … `figS1_criterion`, `si_tables` | panels in `results/figures/`, Supplementary Tables S1–S9 as CSV |

Behaviour runs first because `compute_change_scores` identifies the non-learners, and
every later stage excludes them. On a fresh copy, `config.m` warns that
`results/behaviour/data/non_learners.csv` does not exist yet. This is expected: the file
is written during stage 1.

The model (Fig. 5) is run separately, after stage 4: see
[`model/README.md`](model/README.md).

## Where each paper item comes from

Each script's header lists the paper items it produces, its inputs and its outputs.

| Paper item | Statistics | Figure / table |
|---|---|---|
| Fig. 1c (E-field waveforms, example S–D curve) | – (uses the fits from `fit_io_curves`, `fit_strength_duration`) | `fig1_methods` |
| Fig. 2a; epoch ANOVA, "90%" improvement and range | `training_stats` | `fig2_behaviour` |
| Fig. 2b; retention t-tests | `retention_stats` | `fig2_behaviour` |
| Learning rate (within-block slopes); slope ANOVA | `learning_rate_stats` | – |
| Fig. 2c,d | `behaviour_correlations` | `fig2_behaviour` |
| Fig. 3a–d; Supp. Tables S1–S2 | `sdtc_rheobase_stats` | `fig3_neurophysiology`, `si_tables` |
| Fig. 3e,f; Supp. Tables S4–S5 | `mep_stats` | `fig3_neurophysiology`, `si_tables` |
| Extended Data Fig. 1 | `sdtc_rheobase_relationship` | `figED1_sdtc_rheobase` |
| Extended Data Fig. 2; Supp. Table S3 | `rmt_stats` | `figED2_rmt`, `si_tables` |
| Supp. Fig. S1 | `criterion_sensitivity` | `figS1_criterion` |
| Fig. 4; Extended Data Fig. 3a,b,d,e; Supp. Tables S6A, S7A, S8 | `learning_rate_correlations` | `fig4_learning_rate`, `figED3_partial_correlations`, `si_tables` |
| Extended Data Fig. 3c,f | `intrinsic_vs_mep` | `figED3_partial_correlations` |
| Extended Data Fig. 4; Supp. Tables S6B, S7B, S9 | `retention_correlations` | `figED4_retention`, `si_tables` |
| Fig. 5; model numbers in Results and Methods | `model/` (`exp1_parameter_sensitivity`, `exp2_fingerprint`, `baseline_report`) | `model/experiments/plot_panels.py` |

The figure scripts write one PDF per panel (`fig3a_trained.pdf`, `figED3c.pdf`, …). The
paper's figures were assembled from these panels in Inkscape, where titles, legends, Δ
labels and significance marks were added.

## Data

`data/participants.csv` lists the 37 participants, one row each:

| Column | Meaning |
|---|---|
| `participant_id` | ID used for folder and file names (`S1`, …) |
| `sex`, `age`, `handedness` | demographics |
| `has_tms`, `has_behaviour`, `has_24h` | 1 if that data set exists (one participant's behavioural file was lost; 19 completed the 24 h retention session, 17 after excluding non-learners) |

Two participants did not improve in any practice block or at 1 h retention. They are
identified from the data as non-learners and excluded from all group analyses, which
leaves N = 35 for neurophysiology and N = 34 for behaviour and brain–behaviour analyses.

Each participant has a folder:

```
data/S1/
  tms/PRE1/ … POST3/        one .mat file per TMS trial (PRE1_T1.mat, PRE1_T2.mat, …)
  behaviour/S1_MLTask.mat   the thumb-abduction task
```

- **TMS trial files** were saved by the acquisition software (Synergy). The code uses:
  - `Data`: samples × channels, with columns named in `DataChannelNames` (`Time`, `EMG1`
    = APB, `TMS` = trigger, `EMG2` = ADM)
  - `TrialType`: pulse width and intensity, e.g. `PW90-100`
  - `BlockInfo.cTMSSets`: the stimulator settings for each trial type

  Blocks PRE1 and PRE2 were recorded before training, POST1–3 at 5, 30 and 60 min after
  it.
- **Behaviour files** hold the accelerometer recording of every trial (`rawData`,
  `calibData`: trials × samples × 3 axes, sampled at `fs`), the block of each trial
  (`blockLabels`), and task settings.
- **`data/resources/ctms_wvfrm_2025.mat`** holds the measured cTMS E-field waveforms
  (`wvfrm`, sampled at `fs` = 2 MHz, one column per pulse width in `pw`). The SDTC fit
  and the model both use it.

## Results

```
results/
  behaviour/       data/   intermediate tables (trial peaks, epochs, change scores, slopes,
                           non-learner list)
                   stats/  statistics
                   qc/     quality-control plots (per-participant learning curves)
  tms/             data/   MEP table, input–output fits, RMT and SDTC/rheobase tables,
                           normalised tables used by the figures
                   stats/  statistics; model_targets.json (read by the model)
                   qc/     quality-control plots (input–output curves, S–D fits)
  brain_behaviour/ data/   correlation_data: one row per participant × muscle
                   stats/  correlation results
  tables/          Supplementary Tables S1–S9 (CSV, unrounded)
  figures/         the figure panels (PDF, one per panel)
  model/           model results (see model/README.md)
```

The pipeline reads the `.mat` files. Key tables are also written as CSV, for readers
without MATLAB.

## Reproducibility

- Every random step is seeded: bootstrap confidence intervals use `rng(42)`, and the
  horizontal jitter of points in the bar panels uses `rng(1)`. Re-running the pipeline
  reproduces every result exactly.
- Participants are processed in alphabetical order of their IDs (S1, S10, S11, …). The
  bootstrap resamples depend on this order, so changing it changes the confidence
  intervals slightly.
- Parameter values (time windows, thresholds, fit bounds) are in `code/config.m` and are
  described in the Methods.

## Associated publication

These data and code accompany the article *Behavioural learning engages intrinsic
plasticity in the human motor cortex* (B. Clennell, B. Luo, K. T. Lam, Y. Hu,
A. V. Peterchev, R. Hannah). Figure, table and section numbers in this README refer to
that article. Preprint: <https://doi.org/10.64898/2026.11.19.767269>.

## Licence

- **Data and results** (data item: `data/`, `results/`): Creative Commons Attribution 4.0
  International (CC BY 4.0, <https://creativecommons.org/licenses/by/4.0/>).
- **Code** (code item: `code/`, `model/`): MIT licence, see [`LICENSE`](LICENSE).
- **Third-party code** (keeps its own MIT licence, see
  [`THIRD_PARTY_LICENSES.txt`](THIRD_PARTY_LICENSES.txt)):
  - `code/helpers/+utils/estTimeConstant.m`, the strength–duration fit, by Aman Aberra
    and Angel Peterchev
    ([repository](https://github.com/apeterchev/TMS-strength-duration-time-constant-and-rheobase-estimation---Individual);
    method of Peterchev et al. 2013)
  - `code/helpers/external/+sl`, input-parsing helpers it uses, bundled with it there
    and originally from James Hokanson's
    [matlab_standard_library](https://github.com/JimHokanson/matlab_standard_library)

## Citation

Please cite the collection using its DOI: <https://doi.org/10.18742/c.8820267> (King's
College London research data repository, KORDS), and the associated article (linked from
the collection's page). The two items can also be cited on their own:

- Data and results: <https://doi.org/10.18742/34807857>
- Analysis code: <https://doi.org/10.18742/34922793>

## Contact

Ben Clennell, King's College London — <benjamin.clennell@kcl.ac.uk>
