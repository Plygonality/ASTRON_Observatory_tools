"""On-axis and residual polarisation leakage, and corrections of Q and U."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.units import lambda_squared


@dataclass
class Leakage:
    """Fractional leakage of Stokes I into Q and U, per channel."""

    q: np.ndarray
    u: np.ndarray
    e_q: np.ndarray
    e_u: np.ndarray
    n_sources: int

    @property
    def fraction(self) -> float:
        return float(np.nanmedian(np.hypot(self.q, self.u)))

    def smooth(self, freq_hz: np.ndarray, order: int = 2) -> Leakage:
        """Polynomial in frequency through the leakage per channel.

        Values per channel carry the noise and part of the polarised signal of the sources they were measured from, and correcting with them copies both onto every other source: a false polarised source at the RM of a real one. Instrumental
        leakage varies slowly with frequency and polarised signals rotate quickly, so a low-order fit keeps the first and drops the second.
        """
        x = np.asarray(freq_hz, float)
        x = (x - x.mean()) / max(np.ptp(x) / 2, 1e-30)
        A = np.polynomial.legendre.legvander(x, order)
        out = []
        for v, e in ((self.q, self.e_q), (self.u, self.e_u)):
            ok = np.isfinite(v) & np.isfinite(e) & (e > 0)
            if ok.sum() <= order + 1:
                raise InvalidDataError(f"{ok.sum()} channels are too few for a fit of order {order}.")
            w = 1 / e[ok]
            cov = np.linalg.inv((A[ok] * w[:, None]).T @ (A[ok] * w[:, None]))
            coef = cov @ (A[ok].T @ (v[ok] * w**2))
            chi2 = np.sum(((v[ok] - A[ok] @ coef) * w) ** 2) / (ok.sum() - order - 1)
            out.append((A @ coef, np.sqrt(max(chi2, 1.0) * np.einsum("ci,ij,cj->c", A, cov, A))))
        return Leakage(out[0][0], out[1][0], out[0][1], out[1][1], self.n_sources)


def measure(i: np.ndarray, q: np.ndarray, u: np.ndarray, sigma: np.ndarray, min_sources: int = 5) -> Leakage:
    """Leakage from sources that should be unpolarised. Arrays have shape (source, channel); ``sigma`` is the noise per channel in Q and U.

    Uses the median of Q/I and U/I over the sources, which a few truly polarised ones do not disturb. At low frequencies most sources are depolarised, and residual intrinsic
    polarisation has random angles, so it averages out; it does not at high frequencies, where calibrators known to be unpolarised are needed.
    """
    i, q, u = (np.atleast_2d(np.asarray(x, float)) for x in (i, q, u))
    if i.shape[0] < min_sources:
        raise InvalidDataError(f"Only {i.shape[0]} sources; at least {min_sources} are needed to tell leakage from intrinsic polarisation.")
    fq, fu = q / i, u / i
    n = np.isfinite(fq).sum(0)
    spread = [1.2533 * 1.4826 * np.nanmedian(np.abs(f - np.nanmedian(f, 0)), 0) / np.sqrt(np.maximum(n, 1)) for f in (fq, fu)]
    return Leakage(np.nanmedian(fq, 0), np.nanmedian(fu, 0), *spread, int(i.shape[0]))


def correct(i, q, u, leak: Leakage, axis: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Subtract ``leakage × I`` from Q and U. ``axis`` is the channel axis."""
    sh = [1] * np.ndim(i)
    sh[axis] = -1
    return np.asarray(q) - np.asarray(i) * leak.q.reshape(sh), np.asarray(u) - np.asarray(i) * leak.u.reshape(sh)


def derotate(q, u, freq_hz, rm: float | np.ndarray, axis: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Remove a known Faraday rotation, for example the ionospheric one from :func:`achird_radio.calibration.ionosphere.ionospheric_rm`."""
    sh = [1] * np.ndim(q)
    sh[axis] = -1
    p = (np.asarray(q) + 1j * np.asarray(u)) * np.exp(-2j * np.asarray(rm) * lambda_squared(freq_hz).reshape(sh))
    return p.real, p.imag


def leakage_window(rm_ionosphere: np.ndarray, fwhm: float) -> tuple[float, float]:
    """Faraday depths where instrumental leakage ends up. Leakage is constant in the frame of the telescope, so after an ionospheric correction it moves from 0 to minus the ionospheric RM."""
    r = -np.asarray(rm_ionosphere, float)
    return float(min(r.min(), 0) - fwhm / 2), float(max(r.max(), 0) + fwhm / 2)
