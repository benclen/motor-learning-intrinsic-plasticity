"""SDTC model package: strength–duration modelling of a myelinated axon (PENA fibre).

Shared machinery for the SDTC/rheobase experiments in ``model/experiments/``, so that
the individual experiment scripts cannot silently diverge.

  config.py        SimConfig: every numerical setting, defaults = the paper's settings
  core.py          waveform loading, fibre build, resting-state check, threshold search
  sdtc_fitting.py  SDTC / rheobase fit (leaky-integrator membrane model)
  paths.py         where inputs are read from and outputs written to
"""

from .config import SimConfig, axon_diameter, fibre_diameter_for_axon
from .core import (
    StabilityResult,
    ThresholdResult,
    align_v_rest_and_check,
    assert_grid_aligned,
    assert_integrator_ok,
    baseline_initiation_node,
    build_axon_fiber,
    build_waveform_funcs,
    find_threshold_Vpm,
    load_ctms_waveforms,
    measure_settled_vm,
    run_sd_curve,
    set_node_vm,
    shift_leak_reversals,
)
from .paths import (
    FIGURES_DIR,
    PROJECT_ROOT,
    RESULTS_DIR,
    TARGETS_PATH,
    WAVEFORM_PATH,
    project_relative,
    results_dir,
    run_tag,
)
from .sdtc_fitting import compute_depolarization_factors, est_time_constant

__all__ = [
    "SimConfig",
    "axon_diameter",
    "fibre_diameter_for_axon",
    "FIGURES_DIR",
    "PROJECT_ROOT",
    "RESULTS_DIR",
    "TARGETS_PATH",
    "WAVEFORM_PATH",
    "project_relative",
    "results_dir",
    "run_tag",
    "StabilityResult",
    "ThresholdResult",
    "align_v_rest_and_check",
    "assert_grid_aligned",
    "assert_integrator_ok",
    "baseline_initiation_node",
    "build_axon_fiber",
    "build_waveform_funcs",
    "find_threshold_Vpm",
    "load_ctms_waveforms",
    "measure_settled_vm",
    "run_sd_curve",
    "set_node_vm",
    "shift_leak_reversals",
    "est_time_constant",
    "compute_depolarization_factors",
]
