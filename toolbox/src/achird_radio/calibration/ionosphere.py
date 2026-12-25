"""Ionosphere and clocks: separating delay terms in phase solutions, TEC screens and Faraday rotation.

Phase terms of one antenna relative to the reference antenna:

* clock or tropospheric delay: ``φ = 2π ν τ``;
* differential TEC: ``φ = -8.4479745e9 · dTEC / ν`` rad, with dTEC in TECU and ν in Hz;
* ionospheric Faraday rotation: ``χ = RM λ²``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from achird_radio.calibration.solve import Solutions
from achird_radio.core.contracts import require_array
from achird_radio.core.errors import InvalidDataError

K_TEC = 8.4479745e9  # rad Hz per TECU: e²/(4π ε0 m_e c) · 1e16


def tec_phase(dtec_tecu, freq_hz):
    return -K_TEC * np.asarray(dtec_tecu) / np.asarray(freq_hz)


def clock_phase(delay_s, freq_hz):
    return 2 * np.pi * np.asarray(freq_hz) * np.asarray(delay_s)


def ionospheric_rm(stec_tecu, b_parallel_gauss):
    """Rotation measure in rad m⁻² from slant TEC and the line-of-sight field: ``RM = 2.631e-13 ∫ n_e B dl`` (SI)."""
    return 2.631e-13 * np.asarray(stec_tecu) * 1e16 * np.asarray(b_parallel_gauss) * 1e-4


@dataclass
class ClockTEC:
    clock_s: np.ndarray  # same shape as the input without the frequency axis
    dtec: np.ndarray  # TECU
    e_clock_s: np.ndarray
    e_dtec: np.ndarray
    rms_rad: np.ndarray
    ambiguity_sigma: np.ndarray  # sqrt(Δχ²) to the best solution on another 2π branch; below about 5 the branch is uncertain


def fit_clock_tec(phase: np.ndarray, freq_hz: np.ndarray, weight: np.ndarray | None = None, dtec_range: tuple[float, float] = (-1.0, 1.0),
                  clock_range_s: tuple[float, float] = (-200e-9, 200e-9), fit_clock: bool = True) -> ClockTEC:
    """Fit a delay and a differential TEC to wrapped phases. ``phase`` has frequency as its last axis.

    ``weight`` is 1/σ² of the phase in rad⁻². Without it the noise is estimated from the residuals.

    A grid search maximises ``Re Σ w exp(i(φ - model))``, which does not depend on phase wraps. Gauss-Newton on the wrapped
    residuals then refines the best grid point.

    Clock and TEC are partly degenerate. The combination dTEC = πν/K, τ = 1/(2ν) shifts the phase by almost exactly 2π over a
    narrow band, so other branches fit nearly as well: at 144 MHz the branches are 0.054 TECU and 3.5 ns apart. All nearby
    branches are therefore refined, the one with the lowest χ² is returned, and ``ambiguity_sigma`` says how clearly it won. When
    that is low, use more bandwidth or require continuity in time.
    """
    f = require_array("freq_hz", freq_hz, ndim=1, finite=True).astype(float)
    p = np.asarray(phase, float)
    if p.shape[-1] != len(f):
        raise InvalidDataError(f"The last axis of phase has length {p.shape[-1]}; there are {len(f)} frequencies.")
    n_par = 2 if fit_clock else 1
    if len(f) < n_par + 1:
        raise InvalidDataError(f"Fitting {n_par} parameter(s) needs at least {n_par + 1} frequencies.")
    shape = p.shape[:-1]
    p = p.reshape(-1, len(f))
    w = np.ones_like(p) if weight is None else np.broadcast_to(weight, (*shape, len(f))).reshape(p.shape).astype(float)
    w = np.where(np.isfinite(p) & np.isfinite(w), w, 0.0)
    p = np.nan_to_num(p)
    dead = w.sum(1) <= 0
    # Grid steps of about 1 rad: across the band for the delay, and in absolute phase for the TEC.
    s_tec = 1.0 / (K_TEC / f.min())
    s_clk = 1.0 / (2 * np.pi * f.max())
    if fit_clock:  # step along the delay slope; the TEC step then resolves the absolute phase
        s_clk = min(2.0 / (2 * np.pi * (f.max() - f.min())), 0.25 / f.max())
    tec = np.arange(dtec_range[0], dtec_range[1] + s_tec, s_tec)
    clk = np.arange(clock_range_s[0], clock_range_s[1] + s_clk, s_clk) if fit_clock else np.zeros(1)
    Et, Ec = np.exp(-1j * tec_phase(tec[:, None], f)), np.exp(-1j * clock_phase(clk[:, None], f))
    x = np.empty((len(p), 2))
    for i, zi in enumerate(w * np.exp(1j * p)):
        c = ((Ec * zi) @ Et.T).real
        a, b = np.unravel_index(np.argmax(c), c.shape)
        x[i] = clk[a], tec[b]
    sc = np.array([1e-9, 1e-3])  # scales the design matrix, so that the normal equations are well conditioned
    A = np.stack([2 * np.pi * f * sc[0], -K_TEC / f * sc[1]], -1)
    if not fit_clock:
        A[:, 0] = 0
    N = np.einsum("nf,fi,fj->nij", w, A, A)
    if not fit_clock:
        N[:, 0, 0] = 1
    N[dead] = np.eye(2)
    inv = np.linalg.inv(N)

    def refine(y):
        y = y.copy()
        for _ in range(20):
            r = np.angle(np.exp(1j * (p - (y / sc) @ A.T)))
            dy = np.einsum("nij,nj->ni", inv, np.einsum("nf,nf,fi->ni", w, r, A))
            y += dy * sc
            if np.all(np.abs(dy) < 1e-9):
                break
        r = np.angle(np.exp(1j * (p - (y / sc) @ A.T)))
        return y, (w * r**2).sum(1)

    fc = np.sqrt(f.min() * f.max())
    branch = np.array([1 / (2 * fc), -np.pi * fc / K_TEC]) if fit_clock else np.array([0.0, 2 * np.pi * fc / K_TEC])
    n = np.arange(len(p))
    for _ in range(20):  # the grid may land several branches away, so move until the centre branch wins everywhere
        cand = [refine(x + k * branch) for k in range(-3, 4)]
        X, chi = np.stack([c[0] for c in cand]), np.stack([c[1] for c in cand])
        best = np.argmin(chi - 1e-9 * (np.arange(7) == 3)[:, None], 0)
        x, x2 = X[best, n], chi[best, n]
        if np.all(best == 3):
            break
    distinct = np.abs(X - x)[..., 1] > 0.1 * abs(branch[1])
    other = np.where(distinct, chi, np.inf).min(0)
    dof = np.maximum((w > 0).sum(1) - n_par, 1)
    s2 = x2 / dof if weight is None else np.ones(len(p))
    err = np.sqrt(np.einsum("nii->ni", inv) * s2[:, None]) * sc
    rms = np.sqrt(x2 / np.maximum(w.sum(1), 1e-300))
    amb = np.sqrt(np.maximum(other - x2, 0) / np.maximum(s2, 1e-300))
    x[dead], err[dead], rms[dead], amb[dead] = np.nan, np.nan, np.nan, np.nan
    if not fit_clock:
        err[:, 0] = 0
    return ClockTEC(*(v.reshape(shape) for v in (x[:, 0], x[:, 1], err[:, 0], err[:, 1], rms, amb)))


def clock_tec_from_solutions(sol: Solutions, reference: int = 0, direction: int = 0, **kw) -> ClockTEC:
    """Clock and dTEC with shape (time, ant), from gain solutions averaged over polarisations after referencing."""
    g = sol.referenced(reference).gains[:, :, :, direction]
    with np.errstate(invalid="ignore", divide="ignore"):
        ph = np.angle(np.nansum(g / np.abs(g), axis=-1))
    ph = np.where(np.isfinite(g).any(-1), ph, np.nan)
    return fit_clock_tec(np.moveaxis(ph, 1, -1), sol.freq, **kw)


def fit_tec_screen(pierce_xy_km: np.ndarray, tec: np.ndarray, target_xy_km: np.ndarray, r_diff_km: float = 10.0, beta: float = 5 / 3,
                   noise_tecu: float = 1e-3) -> tuple[np.ndarray, np.ndarray]:
    """Interpolate TEC to other pierce points by Gaussian-process regression with a Kolmogorov structure function.

    The structure function is ``D(r) = (r/r_diff)^β`` in units of (1 mTECU)². The offset is a free parameter,
    as only TEC differences are measured. Returns the prediction and its 1σ uncertainty.
    """
    x, y = require_array("pierce_xy_km", pierce_xy_km, shape=(None, 2)), np.asarray(tec, float)
    q = require_array("target_xy_km", target_xy_km, shape=(None, 2))
    ok = np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(y) < 3:
        raise InvalidDataError("A TEC screen needs at least three pierce points.")
    amp = 1e-6
    D = lambda a, b: amp * (np.linalg.norm(a[:, None] - b[None], axis=-1) / r_diff_km) ** beta  # noqa: E731
    # Ordinary kriging with the semivariogram D/2.
    n = len(y)
    K = np.zeros((n + 1, n + 1))
    K[:n, :n] = 0.5 * D(x, x) - noise_tecu**2 * np.eye(n)
    K[n, :n] = K[:n, n] = 1
    k = np.vstack([0.5 * D(x, q), np.ones(len(q))])
    lam = np.linalg.solve(K, k)
    return lam[:n].T @ y, np.sqrt(np.clip(np.einsum("ij,ij->j", lam, k), 0, None))
