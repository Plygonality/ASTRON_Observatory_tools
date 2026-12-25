"""Run records: what went in, which settings and software were used, and what came out.

Builds on :mod:`achird.core.provenance`. Directory data sets (Measurement Sets, CASA images) are identified
by a tree digest: the SHA-256 over the sorted relative paths, sizes and contents of their files.
"""

from __future__ import annotations

import hashlib
import json
import time
from contextlib import AbstractContextManager
from pathlib import Path
from typing import Any

from achird.core.jsonutil import json_safe
from achird.core.provenance import package_version, sha256_file, software_versions, utc_now

from achird_radio import __version__

SYNTHETIC_NOTICE = "SYNTHETIC DATA: made by the toolbox for testing. Not an observation."
_EXTRA = ("achird-radio", "python-casacore", "ducc0", "radio-beam", "spectral-cube", "dask", "bdsf", "emcee",
          "pyvo", "snakemake", "h5py")


def digest(path: str | Path, *, full: bool = True) -> dict[str, Any]:
    """Identify a file or directory. ``full=False`` hashes names, sizes and times only, for very large Measurement Sets."""
    p = Path(path)
    if p.is_file() and full:
        sha, n = sha256_file(p)
        return {"path": str(p), "kind": "file", "sha256": sha, "nbytes": n}
    files = [p] if p.is_file() else sorted(f for f in p.rglob("*") if f.is_file() and f.name != "table.lock")
    if not files:
        raise FileNotFoundError(p)
    h, total = hashlib.sha256(), 0
    for f in files:
        st = f.stat()
        total += st.st_size
        h.update(f"{f.relative_to(p) if p.is_dir() else f.name}\0{st.st_size}\0".encode())
        h.update(sha256_file(f)[0].encode() if full else str(st.st_mtime_ns).encode())
    return {"path": str(p), "kind": "tree" if p.is_dir() else "file", "nbytes": total,
            "sha256" if full else "fingerprint": h.hexdigest()}


def versions() -> dict[str, Any]:
    v = software_versions()
    v["packages"].update({k: x for k in _EXTRA if (x := package_version(k))})
    v["packages"]["achird-radio"] = __version__
    return v


class RunRecord(AbstractContextManager):
    """Context manager that writes ``<name>.run.json`` when a step ends, whether it succeeded or failed::

        with RunRecord("image", out_dir, params=cfg) as rec:
            rec.add_input(ms)
            ...
            rec.add_output(fits)
    """

    def __init__(self, name: str, out_dir: str | Path, params: Any = None, synthetic: bool | None = None) -> None:
        self.path = Path(out_dir) / f"{name}.run.json"
        self.data: dict[str, Any] = {"step": name, "params": params, "inputs": [], "outputs": [], "tools": [], "metrics": {}}
        if synthetic is not None:
            self.data["data_kind"] = "SYNTHETIC" if synthetic else "OBSERVATION"
            if synthetic:
                self.data["notice"] = SYNTHETIC_NOTICE

    def __enter__(self) -> RunRecord:
        self.data["started_utc"] = utc_now()
        self._t0 = time.perf_counter()
        return self

    def add_input(self, path: str | Path, full: bool = True) -> None:
        self.data["inputs"].append(digest(path, full=full))

    def add_output(self, path: str | Path, full: bool = True) -> None:
        self.data["outputs"].append(digest(path, full=full))

    def add_tool(self, result: Any, version: str | None = None) -> None:
        self.data["tools"].append({**result.to_dict(), "version": version})

    def metric(self, **values: Any) -> None:
        self.data["metrics"].update(values)

    def __exit__(self, exc_type, exc, tb) -> None:
        self.data["seconds"] = round(time.perf_counter() - self._t0, 3)
        self.data["finished_utc"] = utc_now()
        self.data["status"] = "FAILED" if exc_type else "OK"
        if exc_type:
            self.data["error"] = f"{exc_type.__name__}: {exc}"
        self.data["software"] = versions()
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.path.write_text(json.dumps(json_safe(self.data), indent=2, default=str) + "\n", encoding="utf-8")
        return None
