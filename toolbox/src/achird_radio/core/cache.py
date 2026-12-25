"""Content-addressed cache for query results and intermediate products.

An entry's key is the SHA-256 of its inputs, written as canonical JSON. Entries are written to a temporary
name and renamed, so an interrupted run never leaves a truncated entry behind. The location is
``$ACHIRD_RADIO_CACHE_DIR``, by default ``~/.cache/achird-radio``.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
import uuid
from collections.abc import Callable
from pathlib import Path
from typing import Any

from achird.core.provenance import utc_now
from astropy.table import Table


def cache_root() -> Path:
    return Path(os.environ.get("ACHIRD_RADIO_CACHE_DIR") or os.environ.get("APDT_CACHE_DIR") or Path.home() / ".cache" / "achird-radio")


def key_for(**parts: Any) -> str:
    return hashlib.sha256(json.dumps(parts, sort_keys=True, default=str).encode()).hexdigest()


class TableCache:
    """Tables stored as ECSV, which keeps units and metadata, with a JSON file describing the query."""

    def __init__(self, namespace: str, max_age_days: float | None = 30.0, root: str | Path | None = None) -> None:
        self.dir = Path(root or cache_root()) / namespace
        self.max_age_days = max_age_days

    def _paths(self, key: str) -> tuple[Path, Path]:
        return self.dir / f"{key[:32]}.ecsv", self.dir / f"{key[:32]}.json"

    def get(self, key: str) -> Table | None:
        data, meta = self._paths(key)
        if not (data.exists() and meta.exists()):
            return None
        if self.max_age_days is not None and time.time() - data.stat().st_mtime > self.max_age_days * 86400:
            return None
        table = Table.read(data, format="ascii.ecsv")
        table.meta["cache"] = {**json.loads(meta.read_text(encoding="utf-8")), "from_cache": True}
        return table

    def put(self, key: str, table: Table, **describe: Any) -> None:
        self.dir.mkdir(parents=True, exist_ok=True)
        data, meta = self._paths(key)
        tmp = data.with_name(f".{uuid.uuid4().hex}.ecsv")
        clean = table.copy(copy_data=False)
        clean.meta = {}
        try:
            clean.write(tmp, format="ascii.ecsv")
            meta.write_text(json.dumps({"utc": utc_now(), "rows": len(table), **describe}, indent=2, default=str), encoding="utf-8")
            os.replace(tmp, data)
        finally:
            tmp.unlink(missing_ok=True)

    def fetch(self, key: str, make: Callable[[], Table], refresh: bool = False, **describe: Any) -> Table:
        if not refresh and (hit := self.get(key)) is not None:
            return hit
        table = make()
        self.put(key, table, **describe)
        return table
