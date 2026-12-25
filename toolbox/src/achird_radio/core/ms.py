"""Measurement Set access in bounded memory, and a simulator for tests.

Conventions, checked against WSClean's own prediction in ``tests/test_wsclean.py``:

* ``UVW`` is in metres and equals ``antenna2 - antenna1``. A source at direction cosines (l, m, n)
  contributes ``exp(+2πi (u l + v m + w (n - 1)) ν / c)``. Many textbooks use the opposite sign; with
  Measurement Sets that puts every source at the point-mirrored position.
* ``l`` increases to the east and ``m`` to the north of the phase centre.
* :attr:`VisBlock.weight` is ``1/σ²``, where σ is the standard deviation of the real part and of the imaginary part.
"""

from __future__ import annotations

import logging
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError, need
from achird_radio.core.parallel import plan_chunks

logger = logging.getLogger(__name__)
CORR = {5: "RR", 6: "RL", 7: "LR", 8: "LL", 9: "XX", 10: "XY", 11: "YX", 12: "YY", 1: "I", 2: "Q", 3: "U", 4: "V"}
CORR_CODE = {v: k for k, v in CORR.items()}


def _tables():
    return need("casacore.tables", "ms", "Measurement Sets")


@dataclass
class MSInfo:
    path: Path
    n_row: int
    antennas: list[str]
    positions: np.ndarray  # ITRF metres (n_ant, 3)
    freq: list[np.ndarray]  # Hz, one array per spectral window
    corr: list[str]
    phase_center: list[tuple[float, float]]  # degrees (RA, Dec), one per field
    fields: list[str]
    interval: float  # s
    time_range: tuple[float, float]  # MJD seconds
    columns: list[str]
    telescope: str
    synthetic: bool

    @property
    def n_ant(self) -> int:
        return len(self.antennas)

    @property
    def max_baseline(self) -> float:
        d = self.positions[:, None] - self.positions[None]
        return float(np.sqrt((d**2).sum(-1)).max())

    def resolution_arcsec(self, spw: int = 0) -> float:
        """Approximate resolution λ/B_max at the highest frequency."""
        return float(U.C / self.freq[spw].max() / self.max_baseline / U.ARCSEC)

    def summary(self) -> dict[str, Any]:
        return {"path": str(self.path), "telescope": self.telescope, "rows": self.n_row, "antennas": self.n_ant,
                "spectral_windows": len(self.freq), "channels": [len(f) for f in self.freq],
                "freq_mhz": [round(float(min(f.min() for f in self.freq)) / 1e6, 4), round(float(max(f.max() for f in self.freq)) / 1e6, 4)],
                "correlations": self.corr, "fields": self.fields, "interval_s": self.interval,
                "duration_h": round((self.time_range[1] - self.time_range[0]) / 3600, 4),
                "max_baseline_km": round(self.max_baseline / 1e3, 3), "columns": self.columns, "synthetic": self.synthetic}


@dataclass
class VisBlock:
    """A block of rows. ``vis`` has shape (row, chan, corr); ``weight`` and ``flag`` match it."""

    vis: np.ndarray
    weight: np.ndarray
    flag: np.ndarray
    uvw: np.ndarray
    time: np.ndarray
    ant1: np.ndarray
    ant2: np.ndarray
    freq: np.ndarray
    rows: np.ndarray  # row numbers in the Measurement Set

    @property
    def good_weight(self) -> np.ndarray:
        """Weights with flagged and non-finite samples set to zero."""
        return np.where(self.flag | ~np.isfinite(self.vis), 0, self.weight).astype(np.float32)


def info(path: str | Path) -> MSInfo:
    T = _tables()
    path = Path(path)
    if not (path / "table.dat").exists():
        raise InvalidDataError(f"{path} is not a Measurement Set.")
    with T.table(str(path), ack=False) as t:
        cols, n = t.colnames(), t.nrows()
        tr = (float(t.getcell("TIME", 0)), float(t.getcell("TIME", n - 1))) if n else (0.0, 0.0)
        dt = float(t.getcell("EXPOSURE" if "EXPOSURE" in cols else "INTERVAL", 0)) if n else 0.0
        if n:  # rows need not be in time order
            v = t.getcol("TIME")
            tr = (float(v.min()), float(v.max()))
    sub = lambda name: T.table(f"{path}::{name}", ack=False)  # noqa: E731
    with sub("ANTENNA") as t:
        names, pos = list(t.getcol("NAME")), t.getcol("POSITION")
    with sub("SPECTRAL_WINDOW") as t:
        freq = [np.asarray(t.getcell("CHAN_FREQ", i)) for i in range(t.nrows())]
    with sub("POLARIZATION") as t:
        corr = [CORR.get(int(c), str(c)) for c in t.getcell("CORR_TYPE", 0)]
    with sub("FIELD") as t:
        pc = [tuple(np.degrees(np.atleast_2d(t.getcell("PHASE_DIR", i))[0])) for i in range(t.nrows())]
        fields = list(t.getcol("NAME"))
    with sub("OBSERVATION") as t:
        tel = str(t.getcell("TELESCOPE_NAME", 0)) if t.nrows() else ""
        proj = str(t.getcell("PROJECT", 0)) if t.nrows() else ""
    return MSInfo(path, n, names, pos, freq, corr, [(float(r % 360), float(d)) for r, d in pc], fields, dt, tr, cols, tel,
                  proj == "SYNTHETIC")


def iter_blocks(path: str | Path, column: str = "DATA", spw: int = 0, field: int = 0, max_bytes: float | None = None,
                where: str | None = None, per_baseline: bool = False) -> Iterator[VisBlock]:
    """Read a Measurement Set block by block.

    Blocks hold whole time steps, or whole baselines with ``per_baseline=True``, which flagging needs.
    ``max_bytes`` limits the memory of one block; by default it is a quarter of the available memory.
    """
    T = _tables()
    meta = info(path)
    if column not in meta.columns:
        raise InvalidDataError(f"{path} has no column {column}; it has {[c for c in meta.columns if 'DATA' in c]}.")
    freq = meta.freq[spw]
    nc, npol = len(freq), len(meta.corr)
    sel = f"DATA_DESC_ID=={spw} && FIELD_ID=={field}" + (f" && ({where})" if where else "")
    with T.table(str(path), ack=False) as t0:
        order = "ANTENNA1,ANTENNA2,TIME" if per_baseline else "TIME,ANTENNA1,ANTENNA2"
        with t0.query(sel, sortlist=order) as t:
            n = t.nrows()
            if n == 0:
                return
            tim, a1, a2 = t.getcol("TIME"), t.getcol("ANTENNA1"), t.getcol("ANTENNA2")
            change = (np.diff(a1) != 0) | (np.diff(a2) != 0) if per_baseline else np.diff(tim) > 1e-3 * max(meta.interval, 1e-3)
            edges = np.concatenate([[0], np.flatnonzero(change) + 1, [n]])
            largest = int(np.diff(edges).max())
            # complex64 data, float32 weight and one flag byte; doubled for the copies made while reading
            row_bytes = nc * npol * 13 * 2
            limit = plan_chunks(n, row_bytes, max_bytes=max_bytes)[0].stop
            has_ws = "WEIGHT_SPECTRUM" in meta.columns and t.iscelldefined("WEIGHT_SPECTRUM", 0)
            rownr = t.rownumbers()
            i = 0
            while i < len(edges) - 1:
                j = max(i + 1, int(np.searchsorted(edges, edges[i] + max(limit, largest), "right")) - 1)
                s, k = int(edges[i]), int(edges[j] - edges[i])
                vis = t.getcol(column, s, k)
                flag = t.getcol("FLAG", s, k) | t.getcol("FLAG_ROW", s, k)[:, None, None]
                w = t.getcol("WEIGHT_SPECTRUM", s, k) if has_ws else np.broadcast_to(t.getcol("WEIGHT", s, k)[:, None, :], vis.shape)
                yield VisBlock(vis, np.asarray(w, np.float32), flag, t.getcol("UVW", s, k), tim[s:s + k], a1[s:s + k], a2[s:s + k],
                               freq, np.asarray(rownr[s:s + k]))
                i = j


def write_column(path: str | Path, column: str, blocks: Iterator[tuple[np.ndarray, np.ndarray]]) -> None:
    """Write ``(rows, values)`` blocks to a column. A data column that does not exist yet is created from ``DATA``."""
    T = _tables()
    with T.table(str(path), ack=False, readonly=False) as t:
        if column not in t.colnames():
            if column in ("FLAG", "WEIGHT", "WEIGHT_SPECTRUM"):
                raise InvalidDataError(f"{path} has no column {column}.")
            desc = t.getcoldesc("DATA")
            desc["comment"] = f"{column} written by achird-radio"
            t.addcols(T.maketabdesc(T.makecoldesc(column, desc)), {**t.getdminfo("DATA"), "NAME": f"{column}_dm"})
        for rows, values in blocks:
            if len(rows) > 1 and np.all(np.diff(rows) == 1):
                t.putcol(column, values, int(rows[0]), len(rows))
            else:
                with t.selectrows(np.asarray(rows)) as sub:
                    sub.putcol(column, values)


# ---------------------------------------------------------------- simulation

def radec_to_lmn(ra, dec, ra0: float, dec0: float) -> np.ndarray:
    """Direction cosines ``(l, m, n - 1)`` relative to a phase centre. All angles in degrees."""
    a, d, d0 = np.radians(np.asarray(ra, float) - ra0), np.radians(np.asarray(dec, float)), np.radians(dec0)
    l = np.cos(d) * np.sin(a)
    m = np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(a)
    front = np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(a)
    r2 = l**2 + m**2
    # n - 1 without cancellation near the phase centre
    nm1 = np.where(front > 0, -r2 / (1 + np.sqrt(np.clip(1 - r2, 0, None))), front - 1)
    return np.stack([l, m, nm1], -1)


def uvw_from_antennas(pos_itrf: np.ndarray, time_mjd_s: np.ndarray, ra: float, dec: float) -> np.ndarray:
    """Antenna ``(u, v, w)`` in metres with shape (time, ant, 3). A baseline's uvw is ``antenna2 - antenna1``.

    Uses ERFA's celestial-to-terrestrial rotation with UT1 = UTC and no polar motion (errors below 0.1 mm per
    km of baseline), without diurnal aberration. Good for simulation; real data carry their own UVW.
    """
    import erfa

    t = np.atleast_1d(time_mjd_s) / 86400.0
    tt = t + (32.184 + 37.0) / 86400.0
    rot = erfa.c2t06a(2400000.5, tt, 2400000.5, t, 0.0, 0.0)  # celestial -> terrestrial
    a, d = np.radians(ra), np.radians(dec)
    axes = np.array([[-np.sin(a), np.cos(a), 0],
                     [-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)],
                     [np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]])
    return np.einsum("ij,tkj,ak->tai", axes, rot, pos_itrf - pos_itrf.mean(0))


def spiral_array(n_ant: int, max_radius_m: float, lat_deg: float = 52.9, lon_deg: float = 6.87, seed: int = 1) -> np.ndarray:
    """ITRF positions of a made-up log-spiral array. It is not a real station layout."""
    rng = np.random.default_rng(seed)
    r = np.geomspace(0.01, 1.0, n_ant) * max_radius_m
    th = np.arange(n_ant) * 2.399963 + rng.normal(0, 0.1, n_ant)
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    e, n = r * np.cos(th), r * np.sin(th)
    east = np.array([-np.sin(lon), np.cos(lon), 0])
    north = np.array([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)])
    up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    return 6.371e6 * up + e[:, None] * east + n[:, None] * north


@dataclass
class SimConfig:
    ra: float = 180.0
    dec: float = 52.0
    n_ant: int = 24
    max_radius_m: float = 4000.0
    freq_hz: tuple[float, ...] = tuple(144e6 + 195312.5 * np.arange(8))
    n_time: int = 60
    interval_s: float = 120.0
    start_mjd: float = 60000.3
    seed: int = 1
    sefd_noise_jy: float = 0.0  # standard deviation per real and imaginary part, per visibility


def simulate_ms(path: str | Path, cfg: SimConfig, model: np.ndarray | None = None, gains: np.ndarray | None = None) -> MSInfo:
    """Write a synthetic Measurement Set with XX, XY, YX and YY.

    ``model`` holds visibilities of shape (row, chan) for Stokes I, or (row, chan, 4) for the correlations.
    Its rows follow :func:`simulated_layout`. ``gains`` has shape (time, ant, chan, 2) and corrupts the data as
    ``V_pq = g_p M conj(g_q)``. The set is marked as synthetic in OBSERVATION::PROJECT.
    """
    T = _tables()
    path = Path(path)
    if path.exists():
        raise InvalidDataError(f"{path} exists; choose another name.")
    path.parent.mkdir(parents=True, exist_ok=True)
    pos, times, a1, a2, tidx, uvw = simulated_layout(cfg)
    freq = np.asarray(cfg.freq_hz, float)
    nr, nc = len(a1), len(freq)
    vis = np.zeros((nr, nc, 4), np.complex64)
    if model is not None:
        model = np.asarray(model)
        if model.shape == (nr, nc):
            vis[..., 0] = vis[..., 3] = model
        elif model.shape == (nr, nc, 4):
            vis[:] = model
        else:
            raise InvalidDataError(f"model has shape {model.shape}; expected {(nr, nc)} or {(nr, nc, 4)}.")
    if gains is not None:
        g = np.asarray(gains)
        gp, gq = g[tidx, a1], g[tidx, a2].conj()
        for k, (p, q) in enumerate(((0, 0), (0, 1), (1, 0), (1, 1))):
            vis[..., k] *= gp[..., p] * gq[..., q]
    if cfg.sefd_noise_jy > 0:
        rng = np.random.default_rng(cfg.seed + 1000)
        vis += (rng.normal(0, cfg.sefd_noise_jy, (*vis.shape, 2)).astype(np.float32).view(np.complex64))[..., 0]

    extra = [T.makearrcoldesc("DATA", 0j, valuetype="complex", ndim=2, datamanagertype="TiledShapeStMan", datamanagergroup="d"),
             T.makearrcoldesc("WEIGHT_SPECTRUM", 0.0, valuetype="float", ndim=2, datamanagertype="TiledShapeStMan", datamanagergroup="w")]
    ms = T.default_ms(str(path), T.maketabdesc(extra), T.makedminfo(T.maketabdesc(extra), {
        "d": {"DEFAULTTILESHAPE": np.array([4, min(nc, 32), 512], np.int32)}, "w": {"DEFAULTTILESHAPE": np.array([4, min(nc, 32), 512], np.int32)}}))
    ms.addrows(nr)
    w = 1.0 / cfg.sefd_noise_jy**2 if cfg.sefd_noise_jy > 0 else 1.0
    tcol = times[tidx]
    for name, val in {"DATA": vis, "FLAG": np.zeros(vis.shape, bool), "WEIGHT_SPECTRUM": np.full(vis.shape, w, np.float32),
                      "WEIGHT": np.full((nr, 4), w, np.float32), "SIGMA": np.full((nr, 4), w**-0.5, np.float32), "UVW": uvw,
                      "TIME": tcol, "TIME_CENTROID": tcol, "ANTENNA1": a1, "ANTENNA2": a2, "FLAG_ROW": np.zeros(nr, bool),
                      "INTERVAL": np.full(nr, cfg.interval_s), "EXPOSURE": np.full(nr, cfg.interval_s),
                      **{k: np.zeros(nr, np.int32) for k in ("DATA_DESC_ID", "FIELD_ID", "ARRAY_ID", "OBSERVATION_ID", "PROCESSOR_ID",
                                                              "FEED1", "FEED2", "SCAN_NUMBER", "STATE_ID")}}.items():
        ms.putcol(name, val)
    ms.close()

    def fill(name: str, n: int, **cols: Any) -> None:
        with T.table(f"{path}::{name}", ack=False, readonly=False) as t:
            t.addrows(n)
            for k, v in cols.items():
                t.putcol(k, v)

    na = cfg.n_ant
    fill("ANTENNA", na, NAME=[f"SIM{i:03d}" for i in range(na)], STATION=[f"SIM{i:03d}" for i in range(na)], POSITION=pos,
         OFFSET=np.zeros((na, 3)), DISH_DIAMETER=np.full(na, 25.0), MOUNT=["ALT-AZ"] * na, TYPE=["GROUND-BASED"] * na, FLAG_ROW=np.zeros(na, bool))
    df = float(freq[1] - freq[0]) if nc > 1 else 195312.5
    width = np.full((1, nc), abs(df))
    fill("SPECTRAL_WINDOW", 1, NAME=["SIM"], NUM_CHAN=np.array([nc], np.int32), CHAN_FREQ=freq[None], CHAN_WIDTH=width, EFFECTIVE_BW=width,
         RESOLUTION=width, REF_FREQUENCY=np.array([freq.mean()]), TOTAL_BANDWIDTH=np.array([abs(df) * nc]),
         MEAS_FREQ_REF=np.array([5], np.int32), FLAG_ROW=np.zeros(1, bool))
    fill("DATA_DESCRIPTION", 1, SPECTRAL_WINDOW_ID=np.zeros(1, np.int32), POLARIZATION_ID=np.zeros(1, np.int32), FLAG_ROW=np.zeros(1, bool))
    fill("POLARIZATION", 1, NUM_CORR=np.array([4], np.int32), CORR_TYPE=np.array([[9, 10, 11, 12]], np.int32),
         CORR_PRODUCT=np.array([[[0, 0], [0, 1], [1, 0], [1, 1]]], np.int32), FLAG_ROW=np.zeros(1, bool))
    d = np.radians([[[cfg.ra, cfg.dec]]])
    fill("FIELD", 1, NAME=["SYNTHETIC"], CODE=[""], NUM_POLY=np.zeros(1, np.int32), PHASE_DIR=d, DELAY_DIR=d, REFERENCE_DIR=d,
         SOURCE_ID=np.full(1, -1, np.int32), TIME=np.array([times[0]]), FLAG_ROW=np.zeros(1, bool))
    fill("OBSERVATION", 1, TELESCOPE_NAME=["SIMULATED"], OBSERVER=["achird-radio"], PROJECT=["SYNTHETIC"], RELEASE_DATE=np.zeros(1),
         TIME_RANGE=np.array([[times[0], times[-1]]]), FLAG_ROW=np.zeros(1, bool))
    fill("FEED", na, ANTENNA_ID=np.arange(na, dtype=np.int32), FEED_ID=np.zeros(na, np.int32), SPECTRAL_WINDOW_ID=np.full(na, -1, np.int32),
         TIME=np.full(na, times.mean()), INTERVAL=np.full(na, 1e9), NUM_RECEPTORS=np.full(na, 2, np.int32), BEAM_ID=np.zeros(na, np.int32),
         BEAM_OFFSET=np.zeros((na, 2, 2)), POLARIZATION_TYPE={"shape": [na, 2], "array": ["X", "Y"] * na},
         POL_RESPONSE=np.broadcast_to(np.eye(2, dtype=np.complex64), (na, 2, 2)).copy(), POSITION=np.zeros((na, 3)),
         RECEPTOR_ANGLE=np.zeros((na, 2)))
    return info(path)


def simulated_layout(cfg: SimConfig):
    """``(positions, times, ant1, ant2, time_index, uvw)`` for a simulation: cross-correlations only, time-ordered."""
    pos = spiral_array(cfg.n_ant, cfg.max_radius_m, seed=cfg.seed)
    times = cfg.start_mjd * 86400.0 + cfg.interval_s * (np.arange(cfg.n_time) + 0.5)
    i, j = np.triu_indices(cfg.n_ant, 1)
    a1, a2 = np.tile(i, cfg.n_time).astype(np.int32), np.tile(j, cfg.n_time).astype(np.int32)
    tidx = np.repeat(np.arange(cfg.n_time), len(i))
    ant = uvw_from_antennas(pos, times, cfg.ra, cfg.dec)
    return pos, times, a1, a2, tidx, ant[tidx, a2] - ant[tidx, a1]
