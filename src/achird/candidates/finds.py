"""Make :class:`~achird.candidates.store.Find` objects from files, so that results of any tool can go in the catalogue."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from achird.adapters.base import classify_kind, read_acquisition_record
from achird.candidates.store import Find
from achird.core.errors import InvalidDataError
from achird.core.provenance import sha256_file
from achird.core.vocabulary import DataKind


def source(path: str | Path, synthetic: bool = False) -> tuple[str, DataKind]:
    """Checksum and data kind of a file. It counts as an observation only when ACHIRD's own download record belongs to it."""
    path = Path(path)
    sha, _ = sha256_file(path)
    return sha, classify_kind(read_acquisition_record(path, sha), synthetic=synthetic, observatory="given")[0]


def from_table(path: str | Path, reason: str, where: str | None = None, *, ra: str = "ra", dec: str = "dec", snr: str = "snr",
               observatory: str = "", instrument: str = "", filter: str = "") -> list[Find]:
    """The rows of a catalogue (CSV, ECSV, FITS or VOTable) that ``where`` selects, such as ``"alpha < -1.3"``.

    A table that says it is synthetic, or that lies next to the run record of a synthetic run, gives synthetic finds.
    """
    path = Path(path)
    df, synthetic = _read(path)
    if where:
        try:
            df = df.query(where)
        except Exception as exc:  # pandas raises many types here; all of them mean that the condition does not fit the table
            raise InvalidDataError(f"The condition {where!r} does not work for {path.name}: {exc}. Its columns: {', '.join(map(str, df.columns))}.") from exc
    names = {str(c).lower(): c for c in df.columns}
    cols = [names.get(c.lower()) for c in (ra, dec)]
    if None in cols:
        raise InvalidDataError(f"{path.name} has no columns {ra!r} and {dec!r}. Name the columns with the position in degrees; it has {', '.join(map(str, df.columns))}.")
    pos = df[cols].apply(pd.to_numeric, errors="coerce")
    if pos.isna().any(axis=None):
        raise InvalidDataError(f"{int(pos.isna().any(axis=1).sum())} of the {len(df)} rows have no position in degrees.")
    sha, kind = source(path, synthetic)
    s = names.get(snr.lower())
    return [Find(key=f"row:{a:.5f}:{d:.5f}", reason=reason, data_kind=kind, source_file=path.name, source_sha256=sha, ra=a, dec=d,
                 snr=row[s] if s is not None else None, observatory=observatory, instrument=instrument, filter=filter, row=row)
            for a, d, row in zip(pos.iloc[:, 0].astype(float), pos.iloc[:, 1].astype(float), df.to_dict(orient="records"))]


def _read(path: Path) -> tuple[pd.DataFrame, bool]:
    if path.suffix.lower() == ".csv":
        df, meta = pd.read_csv(path), {}
    else:
        from astropy.table import Table

        if not path.is_file():
            raise FileNotFoundError(path)
        try:
            t = Table.read(path)
        except Exception as exc:  # astropy raises a different type for each format
            raise InvalidDataError(f"{path} is not a table that ACHIRD can read (CSV, ECSV, FITS or VOTable): {exc}") from exc
        for c in t.colnames:  # positions in other units, such as hours; plain numbers count as degrees
            if t[c].unit is not None and t[c].unit.is_equivalent("deg") and c.lower().startswith(("ra", "dec")):
                t[c] = t[c].to("deg") if hasattr(t[c], "to") else t[c].quantity.to("deg")
        df, meta = t[[c for c in t.colnames if len(t[c].shape) == 1]].to_pandas(), {str(k).lower(): v for k, v in t.meta.items()}
    kinds = {str(meta.get("data_kind", ""))} | (set(df["data_kind"].astype(str)) if "data_kind" in df else set())
    for p in path.parent.glob("*.run.json"):
        try:
            kinds.add(str(json.loads(p.read_text(encoding="utf-8")).get("data_kind", "")))
        except (OSError, ValueError, AttributeError):
            continue
    return df, bool(kinds & {DataKind.SYNTHETIC.value, DataKind.SIMULATION.value})
