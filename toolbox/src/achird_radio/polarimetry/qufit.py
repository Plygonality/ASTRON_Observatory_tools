"""Direct fits of Q(λ²) and U(λ²), with the model chosen by the BIC."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.units import lambda_squared
from achird_radio.polarimetry import rmsynth


def model(params: np.ndarray, lam2: np.ndarray, kind: str) -> np.ndarray:
    """Complex polarisation. Parameters per component: Re and Im of P at λ²=0, RM, and σ_RM for ``external`` (Burn's external dispersion, ``exp(−2σ²λ⁴)``)."""
    k = 4 if kind == "external" else 3
    out = np.zeros(len(lam2), complex)
    for c in np.reshape(params, (-1, k)):
        x = (c[0] + 1j * c[1]) * np.exp(2j * c[2] * lam2)
        out += x * np.exp(-2 * c[3] ** 2 * lam2**2) if k == 4 else x
    return out


@dataclass
class QUFit:
    kind: str
    n: int
    params: np.ndarray
    errors: np.ndarray
    chi2: float
    dof: int
    bic: float

    @property
    def rm(self) -> np.ndarray:
        return self.params.reshape(self.n, -1)[:, 2]

    @property
    def e_rm(self) -> np.ndarray:
        return self.errors.reshape(self.n, -1)[:, 2]

    @property
    def polarised(self) -> np.ndarray:
        return np.hypot(*self.params.reshape(self.n, -1)[:, :2].T)


def fit(q: np.ndarray, u: np.ndarray, sigma: np.ndarray, freq_hz: np.ndarray, kinds: tuple[str, ...] = ("screen", "external"), max_components: int = 2) -> list[QUFit]:
    """Fit all models and return them with the best (lowest BIC) first. Start values come from RM synthesis with RM-CLEAN.

    The BIC gets an extra ``2 ln N`` per component, with N the number of independent Faraday depths searched. Without it, the highest of many noise peaks is
    accepted as a second component. A difference in BIC under about 6 does not favour either model. Fit fractional q and u (divided by a Stokes I model) when the spectrum is steep.
    """
    from scipy.optimize import least_squares

    ok = np.isfinite(q) & np.isfinite(u) & np.isfinite(sigma) & (np.asarray(sigma) > 0)
    if ok.sum() < 6:
        raise InvalidDataError("Too few valid channels.")
    p, s, f = (np.asarray(q) + 1j * np.asarray(u))[ok], np.asarray(sigma, float)[ok], np.asarray(freq_hz, float)[ok]
    l2 = lambda_squared(f)
    st = rmsynth.setup(f, 1 / s**2)
    noise = rmsynth.fdf_noise(s, st.weights)
    span = min(st.phi_max, 400 * st.fwhm)
    phi = rmsynth.phi_axis(st, span, 8)
    out = []
    for kind in kinds:
        if kind not in ("screen", "external"):
            raise InvalidDataError(f"Unknown model {kind!r}; use screen or external.")
        q0 = np.empty(0)
        for n in range(1, max_components + 1):
            r = p - model(q0, l2, kind) if len(q0) else p
            fdf = rmsynth.synthesize(r.real, r.imag, st, phi)
            j = int(np.argmax(np.abs(fdf)))
            amp = fdf[j] * np.exp(-2j * phi[j] * st.lam2_0)
            start = [amp.real, amp.imag, phi[j]] + ([0.2 / st.lam2.max()] if kind == "external" else [])
            q0 = np.r_[q0, start]
            scale = np.tile([noise, noise, st.fwhm * 0.1] + ([0.1 / st.lam2.max()] if kind == "external" else []), n)

            def res(x, kind=kind):
                d = (model(x, l2, kind) - p) / s
                return np.r_[d.real, d.imag]

            sol = least_squares(res, q0, x_scale=scale, max_nfev=2000)
            q0 = sol.x
            if kind == "external":
                q0[3::4] = np.abs(q0[3::4])
            err = np.sqrt(np.diag(np.linalg.pinv(sol.jac.T @ sol.jac)))
            chi2 = 2 * sol.cost
            out.append(QUFit(kind, n, q0.copy(), err, float(chi2), 2 * len(p) - len(q0), float(chi2 + len(q0) * np.log(2 * len(p)) + 2 * n * np.log(2 * span / st.fwhm))))
    return sorted(out, key=lambda m: m.bic)
