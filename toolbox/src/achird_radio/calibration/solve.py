"""Gain calibration, direction-independent and direction-dependent.

The measurement equation is ``V_pq = Σ_d g_pd M_pq,d conj(g_qd)`` for each diagonal correlation (XX, YY or RR, LL).
Cross-hand correlations are not used in the solve. Full-Jones solving and beam-aware prediction are left to DP3
(:mod:`achird_radio.calibration.dp3`).
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from achird_radio import _kernels
from achird_radio.calibration.skymodel import SkyModel
from achird_radio.core import ms as msio
from achird_radio.core.contracts import require_array
from achird_radio.core.errors import ConvergenceError, InvalidDataError

logger = logging.getLogger(__name__)


@dataclass
class SolveConfig:
    mode: str = "complex"  # "complex", "phase" or "amplitude"
    max_iter: int = 200
    tol: float = 1e-7  # relative change of the gains between averaged iterations
    min_baselines: int = 4  # antennas with fewer usable baselines get no solution
    min_uv_lambda: float = 0.0  # leaves short baselines out of the solve, where the model misses extended emission


@dataclass
class Solutions:
    """Gains with shape (time, freq, ant, dir, pol). Failed solutions are NaN."""

    gains: np.ndarray
    error: np.ndarray  # 1σ of the real and of the imaginary part, with the other antennas held fixed
    chi2_red: np.ndarray  # (time, freq, pol); about 1 for a complete model and correct weights
    iterations: np.ndarray  # (time, freq, pol); negative: not converged
    time: np.ndarray  # MJD s
    freq: np.ndarray  # Hz
    antennas: list[str]
    directions: list[str]
    pols: list[str]
    meta: dict[str, Any] = field(default_factory=dict)

    @property
    def converged_fraction(self) -> float:
        return float(np.mean(self.iterations > 0))

    def referenced(self, ant: int = 0) -> Solutions:
        """Remove the unconstrained phase by setting the phase of one antenna to zero."""
        ref = self.gains[:, :, ant:ant + 1]
        with np.errstate(invalid="ignore", divide="ignore"):
            ph = np.conj(ref) / np.abs(ref)
        return Solutions(self.gains * ph, self.error, self.chi2_red, self.iterations, self.time, self.freq, self.antennas,
                         self.directions, self.pols, {**self.meta, "reference_antenna": self.antennas[ant]})


def solve_arrays(vis: np.ndarray, model: np.ndarray, weight: np.ndarray, ant1: np.ndarray, ant2: np.ndarray, n_ant: int,
                 row_sol: np.ndarray | None = None, chan_sol: np.ndarray | None = None, cfg: SolveConfig | None = None):
    """Solve on arrays. ``model`` has shape (dir, row, chan, pol), or (row, chan, pol) for one direction.

    Returns ``(gains, error, chi2_red, iterations)``.
    """
    cfg = cfg or SolveConfig()
    vis = require_array("vis", vis, ndim=3)
    model = np.asarray(model)
    model = model[None] if model.ndim == 3 else model
    nr, nc, _ = vis.shape
    g, e, x2, it, n = _kernels.solve_gains(
        vis.astype(np.complex64, copy=False), model.astype(np.complex64, copy=False), np.asarray(weight, np.float32),
        np.asarray(ant1, np.int32), np.asarray(ant2, np.int32), np.zeros(nr, np.int32) if row_sol is None else np.asarray(row_sol, np.int32),
        np.zeros(nc, np.int32) if chan_sol is None else np.asarray(chan_sol, np.int32), n_ant, cfg.max_iter, cfg.tol, cfg.mode, cfg.min_baselines)
    # Two real data values per visibility. Free parameters: two per antenna and direction (one if phase- or amplitude-only).
    n_par = (2 if cfg.mode == "complex" else 1) * np.isfinite(g).sum(axis=(2, 3))
    dof = 2 * n - n_par
    with np.errstate(invalid="ignore", divide="ignore"):
        red = np.where(dof > 0, x2 / dof, np.nan)
    return g, e, red, it


def calibrate_ms(path: str | Path, sky: SkyModel | Callable[[msio.VisBlock], np.ndarray], *, column: str = "DATA", solint_time: int = 1,
                 solint_chan: int = 0, directions: bool = False, cfg: SolveConfig | None = None, spw: int = 0, field: int = 0,
                 require_converged: float = 0.0, max_bytes: float | None = None) -> Solutions:
    """Solve for gains from a Measurement Set.

    ``sky`` is a :class:`SkyModel`, or a function that returns the model visibilities of a block with shape
    (dir, row, chan). ``solint_time`` counts time steps and ``solint_chan`` channels; 0 means all of them.
    With ``directions=True`` each patch of the model gets its own gains.
    """
    cfg = cfg or SolveConfig()
    meta = msio.info(path)
    diag = [i for i, c in enumerate(meta.corr) if c in ("XX", "YY", "RR", "LL")]
    if not diag:
        raise InvalidDataError(f"{path} has no parallel-hand correlations: {meta.corr}.")
    ra0, dec0 = meta.phase_center[field]
    names = sky.patches if isinstance(sky, SkyModel) and directions else ["all"]
    if isinstance(sky, SkyModel) and not len(sky):
        raise InvalidDataError("The sky model is empty.")
    nc = len(meta.freq[spw])
    fstep = solint_chan or nc
    csol = np.arange(nc) // fstep
    parts: list[tuple] = []
    # A solution interval must fall inside one block, so a block has to hold whole intervals.
    carry: msio.VisBlock | None = None
    def emit(b: msio.VisBlock) -> None:
        ut, ti = np.unique(b.time, return_inverse=True)
        rsol = ti // (solint_time or len(ut))
        if isinstance(sky, SkyModel):
            m = np.stack([(sky.patch(p) if directions else sky).predict(b.uvw, b.freq, ra0, dec0) for p in names])
        else:
            m = np.asarray(sky(b))
            m = m[None] if m.ndim == 2 else m
            if len(names) != m.shape[0]:
                names[:] = [f"dir_{i:02d}" for i in range(m.shape[0])]
        w = b.good_weight[..., diag].copy()
        if cfg.min_uv_lambda > 0:
            uvl = np.hypot(b.uvw[:, 0], b.uvw[:, 1])[:, None] * b.freq / 299792458.0
            w[uvl < cfg.min_uv_lambda] = 0
        mm = np.repeat(m[..., None], len(diag), -1)
        g, e, x2, it = solve_arrays(b.vis[..., diag], mm, w, b.ant1, b.ant2, meta.n_ant, rsol, csol, cfg)
        parts.append((g, e, x2, it, np.array([ut[rsol_t].mean() for rsol_t in _groups(len(ut), solint_time or len(ut))])))

    for b in msio.iter_blocks(path, column, spw, field, max_bytes):
        b = _join(carry, b)
        ut = np.unique(b.time)
        if solint_time == 0:
            carry = b
            continue
        keep = len(ut) // solint_time * solint_time
        if keep == 0:
            carry = b
            continue
        edge = ut[keep] if keep < len(ut) else np.inf
        emit(_rows(b, b.time < edge))
        carry = _rows(b, b.time >= edge) if keep < len(ut) else None
    if carry is not None:
        emit(carry)
    if not parts:
        raise InvalidDataError(f"{path} has no rows for spectral window {spw} and field {field}.")
    f = np.array([meta.freq[spw][csol == k].mean() for k in range(csol.max() + 1)])
    sol = Solutions(*(np.concatenate([p[k] for p in parts]) for k in range(4)), np.concatenate([p[4] for p in parts]), f, meta.antennas,
                    list(names), [meta.corr[i] for i in diag], {"mode": cfg.mode, "ms": str(path), "column": column})
    logger.info("solved %s: %.1f %% converged, median reduced chi2 %.3f", path, 100 * sol.converged_fraction, np.nanmedian(sol.chi2_red))
    if sol.converged_fraction < require_converged:
        raise ConvergenceError(f"Only {100 * sol.converged_fraction:.1f} % of the solutions converged; {100 * require_converged:.0f} % required.")
    return sol


def _groups(n: int, step: int) -> list[slice]:
    return [slice(i, min(n, i + step)) for i in range(0, n, step)]


def _rows(b: msio.VisBlock, sel: np.ndarray) -> msio.VisBlock:
    return msio.VisBlock(b.vis[sel], b.weight[sel], b.flag[sel], b.uvw[sel], b.time[sel], b.ant1[sel], b.ant2[sel], b.freq, b.rows[sel])


def _join(a: msio.VisBlock | None, b: msio.VisBlock) -> msio.VisBlock:
    if a is None:
        return b
    j = lambda x, y: np.concatenate([x, y])  # noqa: E731
    return msio.VisBlock(j(a.vis, b.vis), j(a.weight, b.weight), j(a.flag, b.flag), j(a.uvw, b.uvw), j(a.time, b.time), j(a.ant1, b.ant1),
                         j(a.ant2, b.ant2), b.freq, j(a.rows, b.rows))


def _nearest(grid: np.ndarray, x: np.ndarray) -> np.ndarray:
    i = np.clip(np.searchsorted(grid, x), 1, max(1, len(grid) - 1))
    if len(grid) == 1:
        return np.zeros(len(x), int)
    return np.where(x - grid[i - 1] <= grid[i] - x, i - 1, i)


def block_gains(sol: Solutions, b: msio.VisBlock, corr: list[str], direction: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """``(g_p, g_q)`` with shape (row, chan, corr) for each row of a block, from the nearest solution in time and frequency."""
    ti, fi = _nearest(sol.time, b.time), _nearest(sol.freq, b.freq)
    pols = {p[0]: i for i, p in enumerate(sol.pols)}  # "X" -> index of XX
    pi, qi = [pols[c[0]] for c in corr], [pols[c[1]] for c in corr]
    g = sol.gains[:, :, :, direction]
    gp = g[ti[:, None, None], fi[None, :, None], b.ant1[:, None, None], np.array(pi)[None, None]]
    gq = g[ti[:, None, None], fi[None, :, None], b.ant2[:, None, None], np.array(qi)[None, None]]
    return gp, gq


def apply_solutions(path: str | Path, sol: Solutions, in_column: str = "DATA", out_column: str = "CORRECTED_DATA", direction: int = 0,
                    update_flags: bool = True, max_amp_ratio: float = 100.0, spw: int = 0, field: int = 0, max_bytes: float | None = None) -> dict[str, float]:
    """Write ``V / (g_p conj(g_q))``. Samples without a usable solution are flagged, never passed through uncorrected."""
    meta = msio.info(path)
    med = np.nanmedian(np.abs(sol.gains))
    n = bad_n = 0
    for b in msio.iter_blocks(path, in_column, spw, field, max_bytes):
        gp, gq = block_gains(sol, b, meta.corr, direction)
        den = gp * np.conj(gq)
        r = np.abs(den) / med**2
        bad = ~np.isfinite(den) | (r < 1 / max_amp_ratio) | (r > max_amp_ratio)
        out = np.where(bad, 0, b.vis / np.where(bad, 1, den)).astype(np.complex64)
        n += bad.size
        bad_n += int(bad.sum())
        msio.write_column(path, out_column, iter([(b.rows, out)]))
        if update_flags and bad.any():
            msio.write_column(path, "FLAG", iter([(b.rows, b.flag | bad.any(-1, keepdims=True))]))
    return {"samples": n, "without_solution": bad_n / max(n, 1)}


def subtract_directions(path: str | Path, sky: SkyModel, sol: Solutions, directions: list[str], in_column: str = "DATA",
                        out_column: str = "SUBTRACTED_DATA", spw: int = 0, field: int = 0, max_bytes: float | None = None) -> None:
    """Peel: subtract the given directions, each corrupted with its own gains, from the data."""
    meta = msio.info(path)
    ra0, dec0 = meta.phase_center[field]
    for b in msio.iter_blocks(path, in_column, spw, field, max_bytes):
        res = b.vis.astype(np.complex128)
        for name in directions:
            gp, gq = block_gains(sol, b, meta.corr, sol.directions.index(name))
            m = sky.patch(name).predict(b.uvw, b.freq, ra0, dec0)[..., None] * np.array([c[0] == c[1] for c in meta.corr])
            res -= np.nan_to_num(gp * m * np.conj(gq))
        msio.write_column(path, out_column, iter([(b.rows, res.astype(np.complex64))]))
