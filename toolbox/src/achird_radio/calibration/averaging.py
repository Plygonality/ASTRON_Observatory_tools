"""Averaging, and the smearing it causes.

The smearing expressions are Bridle & Schwab 1999 (ASP Conf. 180, ch. 18), for a Gaussian beam and square
bandpass and time windows. They give the reduction of the *peak*; integrated flux is conserved.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.special import erf

from achird_radio import _kernels
from achird_radio.core import ms as msio
from achird_radio.core.contracts import require_array, require_positive
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.ms import VisBlock
from achird_radio.core.parallel import available_memory

_OMEGA_E = 7.2921150e-5  # rad/s


def bandwidth_smearing(radius_deg, beam_arcsec: float, chan_width_hz: float, freq_hz: float):
    """Peak response (0 to 1) at ``radius_deg`` from the phase centre, for one channel."""
    beta = (chan_width_hz / freq_hz) * (np.asarray(radius_deg, float) * 3600 / beam_arcsec)
    s = np.sqrt(np.log(2.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.sqrt(np.pi) / (2 * s * beta) * erf(s * beta)
    return np.where(beta < 1e-6, 1.0, r)


def time_smearing(radius_deg, beam_arcsec: float, interval_s: float):
    """Average peak response at ``radius_deg`` for a source near the pole; an upper limit to the loss elsewhere."""
    x = np.asarray(radius_deg, float) * 3600 / beam_arcsec * _OMEGA_E * interval_s
    s = np.sqrt(np.log(2.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.sqrt(np.pi) / (2 * s * x) * erf(s * x)
    return np.where(x < 1e-6, 1.0, r)


def max_averaging(radius_deg: float, beam_arcsec: float, freq_hz: float, max_loss: float = 0.02) -> tuple[float, float]:
    """Largest ``(channel width in Hz, interval in s)`` that each lose no more than ``max_loss`` of the peak."""
    require_positive(radius_deg=radius_deg, beam_arcsec=beam_arcsec, freq_hz=freq_hz, max_loss=max_loss)

    def solve(f, hi):
        lo = 0.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if 1 - float(f(mid)) <= max_loss else (lo, mid)
        return lo

    return (solve(lambda w: bandwidth_smearing(radius_deg, beam_arcsec, w, freq_hz), freq_hz),
            solve(lambda t: time_smearing(radius_deg, beam_arcsec, t), 86400.0 / 4))


@dataclass
class Averaged:
    vis: np.ndarray
    weight: np.ndarray
    flag: np.ndarray
    uvw: np.ndarray
    time: np.ndarray
    ant1: np.ndarray
    ant2: np.ndarray
    freq: np.ndarray


def average_block(b: VisBlock, time_factor: int = 1, chan_factor: int = 1) -> Averaged:
    """Weighted average over ``time_factor`` consecutive time steps and ``chan_factor`` channels.

    Output weights are the sums of the input weights, so ``1/σ²`` weights stay ``1/σ²``. UVW and time are plain
    means over the interval, flagged or not, which keeps them equal for all correlations.
    """
    if time_factor < 1 or chan_factor < 1:
        raise ValueError("averaging factors must be at least 1")
    require_array("vis", b.vis, ndim=3)
    _, tstep = np.unique(b.time, return_inverse=True)
    key = np.stack([tstep // time_factor, b.ant1, b.ant2], -1)
    uniq, out = np.unique(key, axis=0, return_inverse=True)
    out = out.ravel()
    n = len(uniq)
    vis, w = _kernels.average_vis(b.vis, np.ascontiguousarray(b.weight, np.float32), b.flag.astype(np.uint8), out.astype(np.int64), n, chan_factor)
    cnt = np.bincount(out, minlength=n)
    uvw = np.stack([np.bincount(out, b.uvw[:, i], n) / cnt for i in range(3)], -1)
    t0 = b.time.min()  # subtracted so that means of MJD seconds keep their precision
    time = t0 + np.bincount(out, b.time - t0, n) / cnt
    f = np.array([b.freq[i:i + chan_factor].mean() for i in range(0, len(b.freq), chan_factor)])
    return Averaged(vis, w, w <= 0, uvw, time, uniq[:, 1].astype(np.int32), uniq[:, 2].astype(np.int32), f)


def average_ms(src: str | Path, dst: str | Path, time_factor: int = 1, chan_factor: int = 1, column: str = "DATA", spw: int = 0, field: int = 0, max_bytes: float | None = None) -> msio.MSInfo:
    """Write an averaged copy of one spectral window and field, reading a few averaging intervals at a time.

    The new set has DATA, FLAG, WEIGHT_SPECTRUM and the standard columns, and a copy of the subtables. For LOFAR data with Dysco compression, casacore needs the Dysco storage manager to read the input; DP3 is the faster tool there.
    """
    T = msio._tables()
    src, dst = Path(src).resolve(), Path(dst).resolve()
    if dst.exists():
        raise InvalidDataError(f"{dst} exists; choose another name.")
    meta = msio.info(src)
    if chan_factor > len(meta.freq[spw]):
        raise InvalidDataError(f"chan_factor {chan_factor} exceeds the {len(meta.freq[spw])} channels.")
    with T.table(str(src), ack=False) as t, t.query(f"DATA_DESC_ID=={spw} && FIELD_ID=={field}", columns="TIME") as q:
        times = np.unique(q.getcol("TIME"))
        n_row = q.nrows()
    if n_row == 0:
        raise InvalidDataError(f"{src} has no data for spectral window {spw} and field {field}.")
    npol, nc = len(meta.corr), len(meta.freq[spw])
    per_step = n_row / len(times) * nc * npol * 13 * 2
    limit = max_bytes if max_bytes is not None else available_memory() / 4
    n_int = max(1, int(limit // (per_step * time_factor)))
    dst.parent.mkdir(parents=True, exist_ok=True)
    freq = np.array([meta.freq[spw][i:i + chan_factor].mean() for i in range(0, nc, chan_factor)])
    tile = {"DEFAULTTILESHAPE": np.array([npol, min(len(freq), 32), 512], np.int32)}
    extra = T.maketabdesc([T.makearrcoldesc("DATA", 0j, valuetype="complex", ndim=2, datamanagertype="TiledShapeStMan", datamanagergroup="d"),
                           T.makearrcoldesc("WEIGHT_SPECTRUM", 0.0, valuetype="float", ndim=2, datamanagertype="TiledShapeStMan", datamanagergroup="w")])
    out = T.default_ms(str(dst), extra, T.makedminfo(extra, {"d": tile, "w": tile}))
    row = 0
    try:
        for i in range(0, len(times), n_int * time_factor):
            sel = times[i:i + n_int * time_factor]
            pad = 1e-3 * max(meta.interval, 1e-3)
            for b in msio.iter_blocks(src, column, spw, field, 1e18, where=f"TIME>={float(sel[0]) - pad!r} && TIME<={float(sel[-1]) + pad!r}"):
                a = average_block(b, time_factor, chan_factor)
                n = len(a.time)
                out.addrows(n)
                w = a.weight.mean(1)
                dt = np.full(n, meta.interval * time_factor)
                for name, val in {"DATA": a.vis.astype(np.complex64), "WEIGHT_SPECTRUM": a.weight.astype(np.float32), "FLAG": a.flag, "UVW": a.uvw, "TIME": a.time, "TIME_CENTROID": a.time, "ANTENNA1": a.ant1,
                                  "ANTENNA2": a.ant2, "INTERVAL": dt, "EXPOSURE": dt, "WEIGHT": w.astype(np.float32), "SIGMA": np.where(w > 0, np.maximum(w, 1e-30) ** -0.5, 0).astype(np.float32),
                                  "FLAG_ROW": a.flag.all((1, 2)), **{k: np.zeros(n, np.int32) for k in ("DATA_DESC_ID", "FIELD_ID", "ARRAY_ID", "OBSERVATION_ID", "PROCESSOR_ID", "FEED1", "FEED2", "SCAN_NUMBER", "STATE_ID")}}.items():
                    out.putcol(name, val, row, n)
                row += n
    finally:
        out.close()
    for name in ("ANTENNA", "FEED", "OBSERVATION", "POLARIZATION", "FIELD"):
        with T.table(f"{src}::{name}", ack=False) as a, T.table(f"{dst}::{name}", ack=False, readonly=False) as b:
            rows = a.selectrows([field]) if name == "FIELD" else a
            b.addrows(rows.nrows())
            for c in set(a.colnames()) & set(b.colnames()):
                for k in range(rows.nrows()):
                    if rows.iscelldefined(c, k):
                        b.putcell(c, k, rows.getcell(c, k))
    width = np.array([np.abs(np.gradient(meta.freq[spw]))[i:i + chan_factor].sum() for i in range(0, nc, chan_factor)]) if nc > 1 else np.array([_single_width(T, src, spw)])
    with T.table(f"{dst}::SPECTRAL_WINDOW", ack=False, readonly=False) as t:
        t.addrows(1)
        for k, v in {"NUM_CHAN": len(freq), "CHAN_FREQ": freq, "CHAN_WIDTH": width, "EFFECTIVE_BW": width, "RESOLUTION": width, "REF_FREQUENCY": float(freq.mean()), "TOTAL_BANDWIDTH": float(width.sum()),
                     "MEAS_FREQ_REF": 5, "NAME": f"SPW{spw}", "FLAG_ROW": False}.items():
            t.putcell(k, 0, v)
    with T.table(f"{dst}::DATA_DESCRIPTION", ack=False, readonly=False) as t:
        t.addrows(1)
        t.putcell("SPECTRAL_WINDOW_ID", 0, 0)
        t.putcell("POLARIZATION_ID", 0, 0)
    return msio.info(dst)


def _single_width(T, path: Path, spw: int) -> float:
    with T.table(f"{path}::SPECTRAL_WINDOW", ack=False) as t:
        return float(np.abs(t.getcell("CHAN_WIDTH", spw))[0])
