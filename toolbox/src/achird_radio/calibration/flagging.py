"""RFI flagging: AOFlagger where it is installed, and a built-in SumThreshold flagger with the same approach.

The built-in flagger follows Offringa et al. 2010 (MNRAS 405, 155) and 2012 (A&A 539, A95): iterative background
estimation, SumThreshold in time and in frequency, then the scale-invariant rank operator. It uses fixed settings and
knows no telescope-specific strategies, so prefer AOFlagger with its LOFAR or Apertif strategy for production.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from achird_radio import _kernels
from achird_radio.core import ms as msio
from achird_radio.core.contracts import require_array
from achird_radio.core.external import ToolResult, ToolRunner


@dataclass
class FlagConfig:
    threshold: float = 6.0  # threshold for a single sample, in units of σ of the residual
    rho: float = 1.5  # decrease of the threshold per doubling of the window length
    max_window: int = 64  # longest sequence that is tested, in samples
    iterations: int = 3
    smooth_time: float = 5.0  # background kernel σ, in time steps
    smooth_chan: float = 7.0  # background kernel σ, in channels
    eta_time: float = 0.2  # 0 switches the SIR operator off
    eta_chan: float = 0.2


def flag_dynamic_spectra(amplitude: np.ndarray, flags: np.ndarray | None = None, cfg: FlagConfig | None = None) -> np.ndarray:
    """Flag ``(baseline, time, chan)`` amplitudes. Returns a boolean mask that includes the input flags."""
    cfg = cfg or FlagConfig()
    a = require_array("amplitude", amplitude, ndim=3).astype(np.float32, copy=False)
    f = np.zeros(a.shape, np.uint8) if flags is None else require_array("flags", flags, shape=a.shape).astype(np.uint8)
    return _kernels.flag_rfi(a, f, cfg.threshold, cfg.rho, cfg.max_window, cfg.iterations, cfg.smooth_time, cfg.smooth_chan,
                             cfg.eta_time, cfg.eta_chan).astype(bool)


def _bands(freq: np.ndarray) -> list[slice]:
    """Contiguous parts of a frequency axis. Parts of fewer than four channels are too short to flag alone and stay with their neighbour."""
    if len(freq) < 3:
        return [slice(0, len(freq))]
    d = np.abs(np.diff(freq))
    cuts = [0, *(np.flatnonzero(d > 1.5 * np.median(d)) + 1), len(freq)]
    out = [cuts[0]]
    for c in cuts[1:-1]:
        if c - out[-1] >= 4 and len(freq) - c >= 4:
            out.append(c)
    return [slice(int(a), int(b)) for a, b in zip(out, [*out[1:], len(freq)])]


def flag_ms(path: str | Path, cfg: FlagConfig | None = None, column: str = "DATA", spw: int = 0, field: int = 0,
            edge_channels: int = 0, max_bytes: float | None = None, dry_run: bool = False) -> dict[str, Any]:
    """Flag a Measurement Set baseline by baseline and add the result to its FLAG column.

    A sample that is flagged in one correlation is flagged in all of them. Existing flags are kept. Where the frequency axis has a gap, the parts on both sides are treated separately, because a step
    in the bandpass is not interference.
    """
    seen = before = after = 0
    per_ant: dict[int, list[int]] = {}
    updates = []
    for b in msio.iter_blocks(path, column, spw, field, max_bytes, per_baseline=True):
        out = b.flag.copy()
        if edge_channels:
            out[:, :edge_channels] = out[:, -edge_channels:] = True
        edges = np.concatenate([[0], np.flatnonzero((np.diff(b.ant1) != 0) | (np.diff(b.ant2) != 0)) + 1, [len(b.ant1)]])
        for s, e in zip(edges[:-1], edges[1:]):
            amp = np.abs(b.vis[s:e]).transpose(2, 0, 1)
            old = out[s:e].transpose(2, 0, 1)
            new = np.concatenate([flag_dynamic_spectra(amp[..., k], old[..., k], cfg).any(0) for k in _bands(b.freq)], -1)
            out[s:e] |= new[..., None]
            for a in (int(b.ant1[s]), int(b.ant2[s])):
                c = per_ant.setdefault(a, [0, 0])
                c[0] += int(out[s:e].sum())
                c[1] += out[s:e].size
        seen += out.size
        before += int(b.flag.sum())
        after += int(out.sum())
        updates.append((b.rows, out))
        if not dry_run:  # write each block before the next one is read, so memory stays bounded
            msio.write_column(path, "FLAG", iter(updates))
        updates.clear()
    return {"samples": seen, "flagged_before": before / max(seen, 1), "flagged_after": after / max(seen, 1),
            "flagged_per_antenna": {a: n / max(d, 1) for a, (n, d) in sorted(per_ant.items())}, "written": not dry_run}


def bad_antennas(report: dict[str, Any], limit: float = 0.8) -> list[int]:
    """Antennas with more than ``limit`` of their samples flagged; usually best left out of calibration."""
    return [a for a, f in report["flagged_per_antenna"].items() if f > limit]


def run_aoflagger(path: str | Path, strategy: str | Path | None = None, column: str | None = None, threads: int | None = None,
                  runner: ToolRunner | None = None, log: str | Path | None = None, extra: Sequence[str] = ()) -> ToolResult:
    """Run AOFlagger on a Measurement Set. Without ``strategy`` it picks one from the telescope name."""
    path = Path(path).resolve()
    cmd: list[str] = ["aoflagger"]
    mounts = [path]
    if threads:
        cmd += ["-j", str(threads)]
    if strategy:
        cmd += ["-strategy", str(strategy)]
        if Path(strategy).exists():
            mounts.append(Path(strategy).resolve())
    if column:
        cmd += ["-column", column]
    return (runner or ToolRunner.from_environment()).run([*cmd, *extra, str(path)], mounts=mounts, log=log, cwd=path.parent)
