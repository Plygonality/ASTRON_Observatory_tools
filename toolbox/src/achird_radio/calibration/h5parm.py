"""Calibration solutions in H5parm files, the HDF5 layout shared by DP3, LoSoTo, LINC and WSClean.

A file holds solution sets (``sol000``) with solution tables (``amplitude000``, ``phase000``). Each table has the
arrays ``val`` and ``weight``, whose ``AXES`` attribute names their dimensions, and one array per axis.
"""

from __future__ import annotations

from pathlib import Path

import h5py
import numpy as np

from achird_radio import __version__
from achird_radio.calibration.solve import Solutions
from achird_radio.core.errors import InvalidDataError

_AXES = ("time", "freq", "ant", "dir", "pol")


def write_h5parm(path: str | Path, sol: Solutions, positions: np.ndarray | None = None, directions_rad: np.ndarray | None = None,
                 solset: str = "sol000", overwrite: bool = False) -> Path:
    """Write gains as amplitude and phase tables. Failed solutions get value 1 or 0 and weight 0."""
    path = Path(path)
    if path.exists() and not overwrite:
        raise InvalidDataError(f"{path} exists; pass overwrite=True to replace it.")
    path.parent.mkdir(parents=True, exist_ok=True)
    pol = [p[0] if len(set(p)) == 1 else p for p in sol.pols]
    pol = [{"X": "XX", "Y": "YY", "R": "RR", "L": "LL"}.get(p, p) for p in pol]
    ok = np.isfinite(sol.gains)
    dirs = [d if d.startswith("[") else f"[{d}]" for d in sol.directions]
    with h5py.File(path, "w") as f:
        s = f.create_group(solset)
        s.attrs["h5parm_version"] = np.bytes_("1.0")
        ant = np.zeros(len(sol.antennas), dtype=[("name", "S16"), ("position", "<f4", (3,))])
        ant["name"] = [a.encode() for a in sol.antennas]
        if positions is not None:
            ant["position"] = positions
        s.create_dataset("antenna", data=ant)
        src = np.zeros(len(dirs), dtype=[("name", "S128"), ("dir", "<f4", (2,))])
        src["name"] = [d.encode() for d in dirs]
        if directions_rad is not None:
            src["dir"] = directions_rad
        s.create_dataset("source", data=src)
        for kind, val in (("amplitude", np.where(ok, np.abs(sol.gains), 1.0)), ("phase", np.where(ok, np.angle(sol.gains), 0.0))):
            t = s.create_group(f"{kind}000")
            t.attrs["TITLE"] = np.bytes_(kind)
            for name, data in (("val", val.astype("<f8")), ("weight", ok.astype("<f4"))):
                d = t.create_dataset(name, data=data, compression="gzip", shuffle=True)
                d.attrs["AXES"] = np.bytes_(",".join(_AXES))
                d.attrs["HISTORY000"] = np.bytes_(f"written by achird-radio {__version__}")
            t.create_dataset("time", data=np.asarray(sol.time, "<f8"))
            t.create_dataset("freq", data=np.asarray(sol.freq, "<f8"))
            t.create_dataset("ant", data=np.array(sol.antennas, "S16"))
            t.create_dataset("dir", data=np.array(dirs, "S128"))
            t.create_dataset("pol", data=np.array(pol, "S2"))
    return path


def read_h5parm(path: str | Path, solset: str = "sol000", tables: tuple[str, ...] = ("amplitude000", "phase000")) -> Solutions:
    """Read amplitude and phase tables as complex gains. Axes may come in any order, and missing ones are added."""
    amp = phase = meta = None
    with h5py.File(path, "r") as f:
        if solset not in f:
            raise InvalidDataError(f"{path} has no solution set {solset}; it has {list(f)}.")
        s = f[solset]
        found = [t for t in tables if t in s]
        if not found:
            raise InvalidDataError(f"{path}:{solset} has none of {tables}; it has {list(s)}.")
        for name in found:
            t = s[name]
            axes = t["val"].attrs["AXES"]
            axes = (axes.decode() if isinstance(axes, bytes) else str(axes)).split(",")
            v, w = t["val"][()].astype(float), t["weight"][()]
            v = np.where(w > 0, v, np.nan)
            have = [a for a in _AXES if a in axes]
            if set(axes) - set(_AXES):
                raise InvalidDataError(f"{path}:{name} has unsupported axes {axes}.")
            v = v.transpose([axes.index(a) for a in have])
            v = v.reshape([v.shape[have.index(a)] if a in have else 1 for a in _AXES])
            txt = lambda k: [x.decode() for x in t[k][()]] if k in t else [""]  # noqa: B023, E731
            m = {"time": t["time"][()] if "time" in t else np.zeros(1), "freq": t["freq"][()] if "freq" in t else np.zeros(1),
                 "ant": txt("ant"), "dir": txt("dir"), "pol": txt("pol")}
            if meta is not None and (len(m["time"]) != len(meta["time"]) or len(m["freq"]) != len(meta["freq"])):
                raise InvalidDataError(f"{path}: the amplitude and phase tables have different grids; read them one at a time.")
            meta = m
            if name.startswith("amplitude"):
                amp = v
            else:
                phase = v
    g = (1.0 if amp is None else amp) * np.exp(1j * (0.0 if phase is None else phase))
    nan = np.full(g.shape, np.nan)
    return Solutions(g, nan, nan[:, :, 0, 0], np.ones(g[:, :, 0, 0].shape, int), meta["time"], meta["freq"], meta["ant"],
                     [d.strip("[]") for d in meta["dir"]], meta["pol"], {"file": str(path)})
