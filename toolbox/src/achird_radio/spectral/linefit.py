"""Gaussian line fits for every spectrum in a cube, with the number of components chosen by the BIC."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import RadioImage
from achird_radio.core.parallel import pmap
from achird_radio.spectral.cube import NoiseModel, _cube, _noise, velocity


def gaussians(x: np.ndarray, p: np.ndarray) -> np.ndarray:
    a, m, s = np.reshape(p, (-1, 3)).T[..., None]
    return (a * np.exp(-0.5 * ((x - m) / s) ** 2)).sum(0)


def _jac(x: np.ndarray, p: np.ndarray) -> np.ndarray:
    a, m, s = np.reshape(p, (-1, 3)).T[..., None]
    z = (x - m) / s
    g = np.exp(-0.5 * z**2)
    return np.stack([g, a * g * z / s, a * g * z**2 / s], 1).reshape(-1, len(x)).T


def fit_spectrum(x: np.ndarray, y: np.ndarray, err: np.ndarray, max_components: int = 2, min_snr: float = 4.0, noise_correlation: float = 1.0, absorption: bool = False) -> dict:
    """Fit 0 to ``max_components`` Gaussians. ``x`` in km/s. Returns parameters (amplitude, centre, sigma), their errors, BIC and χ².

    A component is added only when it lowers the BIC by more than 6 and its integrated S/N exceeds ``min_snr``. The widths include the instrumental resolution.
    """
    from scipy.optimize import least_squares

    ok = np.isfinite(y) & np.isfinite(err) & (err > 0)
    x, y, e = x[ok], y[ok], err[ok]
    n = len(x) / noise_correlation
    out = {"n": 0, "p": np.empty(0), "e": np.empty(0), "bic": np.inf, "chi2": np.nan, "dof": 0}
    if len(x) < 6:
        return out
    dx = float(np.median(np.abs(np.diff(x))))
    chi0 = float(np.sum((y / e) ** 2)) / noise_correlation
    out.update(bic=chi0, chi2=chi0, dof=int(n))
    p = np.empty(0)
    lo_amp, hi_amp = (-np.inf, np.inf) if absorption else (0.0, np.inf)
    for k in range(1, max_components + 1):
        r = (y - gaussians(x, p)) / e if len(p) else y / e
        # matched filter over widths: a faint broad line has no channel that stands out
        best = (0.0, x[0], dx)
        for w in np.unique(np.round(np.geomspace(1, max(2, len(x) / 3), 8)).astype(int)):
            f = np.convolve(r, np.ones(w) / np.sqrt(w), mode="same")
            i = int(np.argmax(np.abs(f) if absorption else f))
            if abs(f[i]) > abs(best[0]):
                best = (f[i], x[i], w * dx / 2.355)
        i = int(np.argmin(np.abs(x - best[1])))
        h = max(1, int(best[2] / dx))
        amp = float(np.mean((y - (gaussians(x, p) if len(p) else 0))[max(0, i - h):i + h + 1]))
        q0 = np.r_[p, amp if amp != 0 else e[i], best[1], max(best[2], 0.6 * dx)]
        lo, hi = np.tile([lo_amp, x.min(), 0.3 * dx], k), np.tile([hi_amp, x.max(), np.ptp(x)], k)
        q0 = np.clip(q0, np.where(np.isfinite(lo), lo + 1e-9 * dx, lo), np.where(np.isfinite(hi), hi - 1e-9 * dx, hi))
        s = least_squares(lambda q: (gaussians(x, q) - y) / e, q0, jac=lambda q: _jac(x, q) / e[:, None], bounds=(lo, hi), x_scale="jac", max_nfev=200)
        chi2 = 2 * s.cost / noise_correlation
        bic = chi2 + 3 * k * np.log(n)
        cov = np.linalg.pinv(s.jac.T @ s.jac) * noise_correlation
        err_p = np.sqrt(np.diag(cov))
        a, sg = s.x[0::3], s.x[2::3]
        snr = np.abs(a) * np.sqrt(np.sqrt(np.pi) * sg / dx / noise_correlation) / np.median(e)
        if not (bic < out["bic"] - 6 and np.all(snr > min_snr)):
            break
        p = s.x
        o = np.argsort(-np.abs(a * sg))
        idx = (3 * o[:, None] + np.arange(3)).ravel()
        out = {"n": k, "p": s.x[idx], "e": err_p[idx], "bic": bic, "chi2": chi2, "dof": int(max(1, n - 3 * k))}
    return out


@dataclass
class LineFitMaps:
    n: np.ndarray  # components per pixel
    params: np.ndarray  # (component, [amplitude, centre km/s, sigma km/s], y, x), brightest component first
    errors: np.ndarray
    reduced_chi2: np.ndarray

    def flux(self) -> np.ndarray:
        """Integrated line intensity per component, in cube units times km/s."""
        return np.sqrt(2 * np.pi) * self.params[:, 0] * self.params[:, 2]


def _worker(args) -> list[dict]:
    x, ys, err, factor, kw = args
    return [fit_spectrum(x, y, err * f, **kw) for y, f in zip(ys, factor)]


def fit_cube(cube: RadioImage, rest_hz: float = U.HI_REST_HZ, mask2d: np.ndarray | None = None, rms: np.ndarray | NoiseModel | None = None, max_components: int = 2, backend: str = "processes",
             workers: int | None = None, batch: int = 256, **kw) -> LineFitMaps:
    """Fit every spectrum in ``mask2d``. ``backend="mpi"`` spreads the work over MPI ranks."""
    c = _cube(cube)
    v = velocity(c, rest_hz)
    noise = _noise(c, rms)
    if len(noise.channel) != len(v):
        raise InvalidDataError("rms needs one value per channel.")
    m = np.isfinite(np.asarray(c.data)).any(0) if mask2d is None else np.asarray(mask2d, bool)
    pattern = np.ones(m.shape) if noise.pattern is None else noise.pattern
    m = m & np.isfinite(pattern)
    y, x = np.nonzero(m)
    kw["max_components"] = max_components
    jobs = [(v, np.asarray(c.data[:, y[i:i + batch], x[i:i + batch]], float).T, noise.channel, pattern[y[i:i + batch], x[i:i + batch]], kw) for i in range(0, len(y), batch)]
    res = [r for part in pmap(_worker, jobs, backend, workers) for r in part]
    n = np.zeros(m.shape, int)
    par, err, red = np.full((max_components, 3, *m.shape), np.nan), np.full((max_components, 3, *m.shape), np.nan), np.full(m.shape, np.nan)
    for yy, xx, r in zip(y, x, res):
        k = n[yy, xx] = r["n"]
        par[:k, :, yy, xx], err[:k, :, yy, xx] = r["p"].reshape(-1, 3), r["e"].reshape(-1, 3)
        red[yy, xx] = r["chi2"] / r["dof"] if r["dof"] else np.nan
    return LineFitMaps(n, par, err, red)
