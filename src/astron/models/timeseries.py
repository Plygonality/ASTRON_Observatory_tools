"""Light curves: flux versus time for one source.

A light curve is not an image and does not go through the image pipeline.
Times are kept in the file's own system (``time_format``/``time_scale``, e.g.
TESS BTJD in TDB). Fluxes keep the column they came from (``flux_column``),
so SAP and PDCSAP fluxes are never silently mixed.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from astron.core.dq import DQDictionary
from astron.core.errors import InvalidDataError
from astron.core.provenance import ProvenanceRecord
from astron.core.vocabulary import DataKind


@dataclass
class LightCurve:
    time: np.ndarray
    flux: np.ndarray
    observatory: str
    data_kind: DataKind
    provenance: ProvenanceRecord
    flux_err: np.ndarray | None = None
    quality: np.ndarray | None = None
    quality_dictionary: DQDictionary | None = None
    time_format: str | None = None
    time_scale: str | None = None
    time_offset: float | None = None
    flux_unit: str | None = None
    flux_column: str | None = None
    target: str | None = None
    ra_deg: float | None = None
    dec_deg: float | None = None
    band: str | None = None
    sector: int | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.time = np.asarray(self.time, dtype=np.float64)
        self.flux = np.asarray(self.flux, dtype=np.float64)
        if self.time.ndim != 1 or self.flux.shape != self.time.shape:
            raise InvalidDataError("time and flux must be 1-D arrays of equal length.")
        if self.flux_err is not None:
            self.flux_err = np.asarray(self.flux_err, dtype=np.float64)
            if self.flux_err.shape != self.time.shape:
                raise InvalidDataError("flux_err length does not match time.")
        if self.quality is not None:
            self.quality = np.asarray(self.quality)
            if self.quality.shape != self.time.shape:
                raise InvalidDataError("quality length does not match time.")
        if not isinstance(self.data_kind, DataKind):
            self.data_kind = DataKind(self.data_kind)
        for arr in (self.time, self.flux, self.flux_err, self.quality):
            if arr is not None:
                arr.flags.writeable = False

    def __len__(self) -> int:
        return int(self.time.size)

    def good_mask(self, policy: str = "DEFAULT") -> np.ndarray:
        """Cadences with finite time and flux that pass the quality policy."""
        good = np.isfinite(self.time) & np.isfinite(self.flux)
        if self.quality is None or policy == "INCLUDE_ALL":
            return good
        q = self.quality.astype(np.int64)
        if policy == "EXCLUDE_NONZERO" or self.quality_dictionary is None:
            return good & (q == 0)
        d = self.quality_dictionary
        return good & ((q & d.bits_for(d.default_exclude)) == 0)

    def summary(self) -> dict[str, Any]:
        good = self.good_mask()
        return {
            "observatory": self.observatory,
            "target": self.target,
            "ra_deg": self.ra_deg,
            "dec_deg": self.dec_deg,
            "band": self.band,
            "sector": self.sector,
            "n_cadences": len(self),
            "n_good": int(good.sum()),
            "time_format": self.time_format,
            "time_scale": self.time_scale,
            "time_offset": self.time_offset,
            "flux_unit": self.flux_unit,
            "flux_column": self.flux_column,
            "flux_err_status": "PRESENT" if self.flux_err is not None else "ABSENT",
            "quality_dictionary": None if self.quality_dictionary is None else self.quality_dictionary.name,
            "data_kind": self.data_kind.value,
            "provenance": self.provenance.to_dict(),
        }
