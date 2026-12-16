"""Fit strength-duration time constant (SDTC) and rheobase.

Python version of code/helpers/+utils/estTimeConstant.m (Peterchev et al. 2013 /
Aberra et al. 2019), the fit applied to the experimental data.
Treats the membrane as a first-order low-pass filter with time constant τ_m,
finds the peak of the filtered waveform (depolarization factor), and fits
τ_m and rheobase by least-squares.

Optimiser (changed 14 Oct 2026; the model and residual are unchanged). The fit used
to be a 2-parameter ``least_squares`` (TRF, finite-difference Jacobian). The
depolarisation factor is a max() over *sampled* filtered waveforms, so the cost has
a kink wherever a waveform's peak sample steps by one (0.5 µs) as τ_m moves, and
TRF could stall on such a kink short of the minimum — e.g. PENA 3.66 µm, gNaT
1.0503×: SDTC 0.8 µs low, rheobase 0.24% high, a 0.23 pp step in ΔRh that broke the
exp2 root-find. Tightening ftol/xtol/gtol or rescaling τ does not fix it. Now: the
residual is linear in rheobase, so rheobase is solved in closed form for each τ_m
(variable projection), and τ_m is found derivative-free — a log-spaced grid over
the bounds, then bounded Brent refinement around the best grid point. Agrees with
a brute-force grid to <=5e-4% on every stored PENA 3.66 µm S-D curve, and with the
old fit to ~1e-4% wherever the old fit had converged.
"""

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal import lfilter


def est_time_constant(thresholds, fs, waveforms,
                      tau_m0=200e-6, mt_b0=30,
                      tau_m_lb=10e-6, tau_m_ub=100e-3,
                      mt_b_lb=1, mt_b_ub=5000, n_grid=200):
    """
    Estimate membrane time constant and rheobase.

    Parameters
    ----------
    thresholds : array-like
        Threshold values, one per pulse width (V/m or any consistent unit).
    fs : float
        Sampling frequency of waveforms (Hz).
    waveforms : ndarray, shape (n_samples, n_pulsewidths)
        Normalized waveform array (same as loaded from .mat file).
    tau_m0, mt_b0 : float
        Initial guesses. Unused since the optimiser became a global 1-D search
        (module docstring); kept so existing call sites are unchanged.
    tau_m_lb, tau_m_ub : float
        Bounds for time constant (seconds).
    mt_b_lb, mt_b_ub : float
        Bounds for rheobase.
    n_grid : int
        Points in the log-spaced τ_m grid that seeds the Brent refinement.

    Returns
    -------
    tau_us : float
        Estimated membrane time constant in µs.
    rheobase : float
        Estimated rheobase in same units as thresholds.
    cost : float
        0.5 × squared norm of the residual (the same definition least_squares used).
    """
    mt = np.asarray(thresholds, dtype=np.float64).ravel()
    wvfrms = np.asarray(waveforms, dtype=np.float64)

    def rheobase_and_cost(tau_m):
        depol = compute_depolarization_factors(fs, wvfrms, tau_m)
        # Model: threshold = rheobase / depolarization_factor; the residual
        # predicted/measured - 1 = mt_b * g - 1 is linear in mt_b.
        g = 1.0 / (depol * mt)
        mt_b = float(np.clip(g.sum() / (g @ g), mt_b_lb, mt_b_ub))
        r = mt_b * g - 1.0
        return mt_b, 0.5 * float(r @ r)

    grid = np.linspace(np.log(tau_m_lb), np.log(tau_m_ub), n_grid)
    grid_cost = [rheobase_and_cost(np.exp(x))[1] for x in grid]
    k = int(np.argmin(grid_cost))
    res = minimize_scalar(lambda x: rheobase_and_cost(np.exp(x))[1],
                          bounds=(grid[max(k - 1, 0)], grid[min(k + 1, n_grid - 1)]),
                          method="bounded", options={"xatol": 1e-10})
    tau_m = float(np.exp(res.x if res.fun <= grid_cost[k] else grid[k]))
    rheobase, cost = rheobase_and_cost(tau_m)

    return tau_m * 1e6, rheobase, cost


def compute_depolarization_factors(fs, waveforms, tau_m_s):
    """
    Compute depolarization factor for each waveform at a given τ_m.

    Useful for diagnostics and plotting the S-D model prediction.

    Parameters
    ----------
    fs : float
        Sampling frequency (Hz).
    waveforms : ndarray, shape (n_samples, n_pulsewidths)
        Normalized waveforms.
    tau_m_s : float
        Membrane time constant in seconds.

    Returns
    -------
    depol_factors : ndarray
        Peak of filtered waveform for each pulse width.
    """
    coeff = 1.0 / (1.0 + 2.0 * tau_m_s * fs)
    b = np.array([coeff, coeff])
    a = np.array([1.0, (1.0 - 2.0 * tau_m_s * fs) / (1.0 + 2.0 * tau_m_s * fs)])

    n_pw = waveforms.shape[1]
    return np.array([np.max(lfilter(b, a, waveforms[:, i])) for i in range(n_pw)])
