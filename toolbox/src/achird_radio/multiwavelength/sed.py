"""Radio to infrared spectral energy distributions: models, fits with upper limits, luminosities and the infrared-radio correlation."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np

from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError

H = 6.62607015e-34
L_SUN = 3.828e26  # W, IAU nominal
MPC = 3.0856775814913673e22  # m


def power_law(nu, log_s0, alpha, nu0=1.4e9):
    return 10**log_s0 * (np.asarray(nu) / nu0) ** alpha


def curved_power_law(nu, log_s0, alpha, q, nu0=1.4e9):
    """``S = S0 (ν/ν0)^α exp(q ln²(ν/ν0))``; q < 0 for a spectrum that turns over."""
    x = np.log(np.asarray(nu) / nu0)
    return 10**log_s0 * np.exp(alpha * x + q * x**2)


def thermal_nonthermal(nu, log_s0, alpha, f_th, nu0=1.4e9):
    """Synchrotron plus optically thin free-free emission (α = −0.1), with ``f_th`` the thermal fraction at ν0."""
    x = np.asarray(nu) / nu0
    return 10**log_s0 * ((1 - f_th) * x**alpha + f_th * x**-0.1)


def absorbed_power_law(nu, log_s0, alpha, log_nu_t, nu0=1.4e9):
    """Synchrotron behind a free-free absorbing screen with optical depth 1 at ν_t: ``S0 (ν/ν0)^α exp(−(ν/ν_t)^−2.1)``."""
    nu = np.asarray(nu)
    return 10**log_s0 * (nu / nu0) ** alpha * np.exp(-((nu / 10**log_nu_t) ** -2.1))


def modified_blackbody(nu, log_s0, temp, beta, z=0.0, nu0=3.5e11):
    """Optically thin dust, normalised at the observed frequency ν0. ``temp`` is the rest-frame dust temperature in K; the CMB is not included."""
    def g(n):
        r = np.asarray(n) * (1 + z)
        return r ** (3 + beta) / np.expm1(np.minimum(H * r / (U.K_B * temp), 700))

    return 10**log_s0 * g(nu) / g(nu0)


MODELS: dict[str, tuple[Callable, dict[str, tuple[float, float]]]] = {
    "power_law": (power_law, {"log_s0": (-9, 5), "alpha": (-4, 4)}),
    "curved_power_law": (curved_power_law, {"log_s0": (-9, 5), "alpha": (-4, 4), "q": (-2, 2)}),
    "thermal_nonthermal": (thermal_nonthermal, {"log_s0": (-9, 5), "alpha": (-2, -0.3), "f_th": (0, 1)}),
    "absorbed_power_law": (absorbed_power_law, {"log_s0": (-9, 5), "alpha": (-3, 1), "log_nu_t": (6, 10.5)}),
    "modified_blackbody": (modified_blackbody, {"log_s0": (-9, 5), "temp": (5, 100), "beta": (0.5, 3)}),
}


@dataclass
class SEDFit:
    model: str
    names: tuple[str, ...]
    params: np.ndarray
    errors: np.ndarray  # from the curvature at the maximum; use the posterior when a parameter is near its bound
    cov: np.ndarray
    minus2lnl: float
    n_data: int
    bic: float
    fixed: dict

    def __call__(self, nu):
        return MODELS[self.model][0](nu, *self.params, **self.fixed)

    def log_likelihood(self, theta, nu, s, e, limit) -> float:
        return -0.5 * _m2lnl(MODELS[self.model][0], theta, self.fixed, nu, s, e, limit)


def _m2lnl(f, theta, fixed, nu, s, e, limit) -> float:
    from scipy.special import log_ndtr

    m = f(nu, *theta, **fixed)
    r = (s - m) / e
    v = np.sum(np.where(limit, 0, r) ** 2) - 2 * np.sum(np.where(limit, log_ndtr(np.where(limit, r, 0)), 0.0))
    return float(v) if np.isfinite(v) else 1e300


def fit(model: str, nu: Sequence[float], s: Sequence[float], e: Sequence[float], limit: Sequence[bool] | None = None, bounds: dict[str, tuple[float, float]] | None = None, **fixed) -> SEDFit:
    """Maximum-likelihood fit in linear flux, so that faint and negative measurements enter correctly.

    For upper limits set ``limit`` and give the limit as ``s`` with the 1σ noise as ``e``: the likelihood is then the probability that the measurement falls below it. When the flux measured at the position is
    known, use that with its error instead. Add calibration errors in quadrature, and treat measurements that share a calibration with care, since their errors are correlated.
    """
    from scipy.optimize import minimize

    if model not in MODELS:
        raise InvalidDataError(f"Unknown model {model!r}; available: {sorted(MODELS)}.")
    f, bnd = MODELS[model]
    b = {**bnd, **(bounds or {})}
    if set(b) != set(bnd):
        raise InvalidDataError(f"{model} has parameters {tuple(bnd)}.")
    nu, s, e = (np.asarray(x, float) for x in (nu, s, e))
    lim = np.zeros(len(nu), bool) if limit is None else np.asarray(limit, bool)
    ok = np.isfinite(nu) & np.isfinite(s) & np.isfinite(e) & (e > 0)
    nu, s, e, lim = nu[ok], s[ok], e[ok], lim[ok]
    names = tuple(bnd)
    if (~lim).sum() < len(names):
        raise InvalidDataError(f"{(~lim).sum()} measurements cannot constrain the {len(names)} parameters of {model}.")
    lo, hi = np.array([b[n] for n in names], float).T
    det = np.nonzero(~lim & (s > 0))[0]
    if len(det) == 0:
        raise InvalidDataError("There is no positive measurement to start from.")
    rng = np.random.default_rng(0)
    best = None
    for k in range(24):
        x0 = lo + (hi - lo) * (0.5 if k == 0 else rng.uniform(0.1, 0.9, len(lo)))
        i = det[k % len(det)]
        with np.errstate(all="ignore"):
            x0[0] = 0.0
            m = f(nu[i:i + 1], *x0, **fixed)[0]
        x0[0] = np.clip(np.log10(s[i] / m), lo[0], hi[0]) if np.isfinite(m) and m > 0 else np.log10(s[i])
        with np.errstate(all="ignore"):
            r = minimize(lambda t: _m2lnl(f, np.clip(t, lo, hi), fixed, nu, s, e, lim) + 1e6 * np.sum(np.maximum(lo - t, 0) + np.maximum(t - hi, 0)), x0, method="Nelder-Mead",
                         options={"maxiter": 4000, "maxfev": 4000, "xatol": 1e-7, "fatol": 1e-7, "adaptive": True})
        if best is None or r.fun < best.fun:
            best = r
    x = np.clip(best.x, lo, hi)
    n = len(x)
    h = np.maximum(1e-4 * np.abs(x), 1e-4 * (hi - lo) * 0.01)
    F = np.empty((n, n))
    g = lambda t: _m2lnl(f, t, fixed, nu, s, e, lim)  # noqa: E731
    for i in range(n):
        for j in range(n):
            di, dj = np.eye(n)[i] * h[i], np.eye(n)[j] * h[j]
            F[i, j] = (g(x + di + dj) - g(x + di - dj) - g(x - di + dj) + g(x - di - dj)) / (4 * h[i] * h[j]) / 2
    cov = np.linalg.pinv(F)
    with np.errstate(invalid="ignore"):
        err = np.sqrt(np.diag(cov))
    return SEDFit(model, names, x, err, cov, best.fun, len(nu), float(best.fun + n * np.log(len(nu))), fixed)


def radio_luminosity(s_jy, freq_obs, freq_rest, alpha, z, cosmology=None):
    """Rest-frame monochromatic luminosity in W/Hz: ``4π D_L² S (1+z)^−(1+α)``, scaled from the observed to the wanted rest frequency with ``alpha``."""
    from astropy.cosmology import Planck18

    d = (cosmology or Planck18).luminosity_distance(z).value * MPC
    return 4 * np.pi * d**2 * np.asarray(s_jy) * U.JY * (1 + np.asarray(z)) ** -(1 + np.asarray(alpha)) * (freq_rest / freq_obs) ** np.asarray(alpha)


def infrared_luminosity(fit_: SEDFit, z: float, lam_um: tuple[float, float] = (8.0, 1000.0), cosmology=None) -> float:
    """Luminosity (L☉) of a fitted dust model between two rest-frame wavelengths. A single modified blackbody lacks the warm dust below about 50 µm, so it underestimates L(8-1000 µm)."""
    from astropy.cosmology import Planck18

    d = (cosmology or Planck18).luminosity_distance(z).value * MPC
    nu = np.geomspace(U.C / (lam_um[1] * 1e-6), U.C / (lam_um[0] * 1e-6), 2000) / (1 + z)
    return float(4 * np.pi * d**2 * np.trapezoid(fit_(nu) * U.JY, nu) / L_SUN)


def q_ir(l_ir_lsun, l_radio_w_hz):
    """``q = log10(L_IR / 3.75e12 Hz) − log10(L_1.4GHz)`` with L_IR in W; about 2.6 for star-forming galaxies, with a scatter of 0.2-0.3 dex. Much lower values indicate an AGN."""
    return np.log10(np.asarray(l_ir_lsun) * L_SUN / 3.75e12) - np.log10(np.asarray(l_radio_w_hz))
