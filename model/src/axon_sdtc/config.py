"""Central simulation configuration for the SDTC model.

One frozen dataclass. Every numerical simulation setting lives here; nothing
else in the codebase may hardcode one.

The defaults are the settings every number in the paper was produced with (PENA
model, 3.66 µm fibre = 2.0 µm axon, threshold bounds -2500 / -10 V/m), so the
experiment scripts need no command-line flags. The MRG model is only used by
``experiments/check_regression.py``, which sets it explicitly.
"""

from __future__ import annotations

from dataclasses import dataclass

# PENA logs a warning above 5.7 µm (its refit polynomials are valid 1.011–16 µm
# but the small-diameter fit degrades past 5.7). Mirror that here so the CLI warns
# before the long run rather than mid-run.
_PENA_WARN_ABOVE_UM = 5.7


def validate_diameter(fiber_model: str, diameter: float) -> None:
    """Check ``diameter`` is inside the PENA model's valid range.

    Raises ``ValueError`` outside 1.011–16 µm; prints a warning (does not raise)
    above 5.7 µm, matching PyFibers' own logged warning.
    """
    if fiber_model != "PENA":
        raise ValueError(f"Only the PENA model is used in this project, got {fiber_model!r}.")
    if not (1.011 <= diameter <= 16.0):
        raise ValueError(
            f"Diameter {diameter} µm outside PENA valid range (1.011–16.0 µm).")
    if diameter > _PENA_WARN_ABOVE_UM:
        print(f"  WARNING: PENA diameter {diameter} µm is above {_PENA_WARN_ABOVE_UM} µm; "
              "the small-diameter refit degrades there (PyFibers logs this too).")


def axon_diameter(fiber_model: str, diameter: float) -> float:
    """Internodal axon diameter (µm, inside the myelin) for a fibre diameter.

    Read from PyFibers' own geometry polynomial (``axon_diam``) so it can never
    drift from what ``build_fiber`` actually builds. PENA: ``0.553·D − 0.024``.
    Only the interpolated models have a continuous mapping.
    """
    from pyfibers.models.mrg import fiber_parameters_all
    if fiber_model not in ("PENA", "MRG_INTERPOLATION"):
        raise ValueError(f"No continuous axon-diameter mapping for {fiber_model!r}.")
    return float(fiber_parameters_all[fiber_model]["axon_diam"](diameter))


def fibre_diameter_for_axon(fiber_model: str, axon_diam: float) -> float:
    """Inverse of :func:`axon_diameter`: the fibre diameter whose internodal axon is
    ``axon_diam`` µm. Solved numerically (both polynomials are monotone over the
    models' valid ranges), so it stays correct if PyFibers changes its fit.
    """
    from scipy.optimize import brentq
    return float(brentq(lambda d: axon_diameter(fiber_model, d) - axon_diam,
                        0.5, 20.0, xtol=1e-12))


@dataclass(frozen=True)
class SimConfig:
    """Immutable bundle of every numerical setting for a threshold search / S-D curve."""

    # -- geometry ---------------------------------------------------------
    # 3.66 µm fibre = 2.0 µm internodal axon diameter (Methods, "Model architecture").
    diameter: float = 3.66            # µm, PENA valid 1.011–16
    n_nodes: int = 25
    passive_end_nodes: int | bool = True
    # The small-calibre MRG refit of Peña, Pelot & Grill (PyFibers' FiberModel.PENA).
    # Every geometric parameter is a polynomial in diameter, so any diameter can be
    # built, which the diameter sweep and exp2's matched value need.
    fiber_model: str = "PENA"

    # -- integration ------------------------------------------------------
    dt: float = 0.0005                # ms
    tstop: float = 2.0                # ms
    t_init_ss: float = -200.0         # ms
    dt_init_ss: float = 5.0           # ms
    temperature: float = 37.0         # °C

    # -- stimulus ---------------------------------------------------------
    pulse_start: float = 0.1          # ms, offset applied to the waveform record
    target_pws_us: tuple = (30, 60, 90, 120)

    # -- threshold search -------------------------------------------------
    # Thresholds are searched with negative stimamp (PyFibers' cathodic
    # convention) and reported as abs(...). |stimamp_top| > |stimamp_bottom|
    # and both must share a sign, or find_threshold raises.
    # -2500 V/m is supra-threshold and -10 V/m sub-threshold for every condition in
    # the paper (fibres from 1.85 to 5.47 µm), so one bound pair serves them all. The
    # search fails loudly if a pair does not bracket (core.find_threshold_Vpm).
    stimamp_top: float = -2500.0      # V/m, must be supra-threshold
    stimamp_bottom: float = -10.0     # V/m, must be sub-threshold
    termination_mode: str = "percent"
    # In "percent" mode PyFibers compares abs((bottom - top) / top) against
    # abs(tolerance / 100). So 1e-3 means 0.001%, i.e. 1e-5 relative.
    # Percent (not absolute) is deliberate: SDTC is fitted from ratios across
    # pulse width, so uniform *relative* resolution is wanted.
    termination_tolerance: float = 1e-3   # percent  => 1e-5 relative
    ap_detect_location: float = 0.5
