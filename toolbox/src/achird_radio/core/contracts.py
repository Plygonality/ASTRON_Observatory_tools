"""Input and output contracts.

Tools exchange a small number of standard objects:

* source catalogues: an :class:`astropy.table.QTable`-compatible table that satisfies :data:`SOURCE_SCHEMA`;
* images and cubes: :class:`achird_radio.core.image.RadioImage`;
* visibilities: :class:`achird_radio.core.ms.VisBlock`.

A schema is checked where data enters a tool, so a missing column or a wrong unit fails there and not three
steps later as a wrong number.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError


@dataclass(frozen=True)
class Column:
    name: str
    unit: str | None = None
    required: bool = True
    doc: str = ""


@dataclass(frozen=True)
class Schema:
    name: str
    columns: tuple[Column, ...]

    def __getitem__(self, name: str) -> Column:
        for c in self.columns:
            if c.name == name:
                return c
        raise KeyError(name)

    def validate(self, table: Table, convert: bool = True) -> Table:
        """Return a table that satisfies the schema, or raise :class:`InvalidDataError`.

        Units that are compatible are converted when ``convert`` is true. A column without a unit where the
        schema expects one is an error: units are never guessed.
        """
        missing = [c.name for c in self.columns if c.required and c.name not in table.colnames]
        if missing:
            raise InvalidDataError(f"{self.name}: missing required column(s) {missing}. Present: {table.colnames[:30]}")
        out = table.copy(copy_data=False)
        for c in self.columns:
            if c.name not in out.colnames or c.unit is None:
                continue
            have = out[c.name].unit
            want = u.Unit(c.unit)
            if have is None:
                raise InvalidDataError(f"{self.name}: column {c.name!r} has no unit; expected {c.unit}. "
                                       "Set it explicitly, for example table[name].unit = ...")
            if have != want:
                if not convert or not u.Unit(have).is_equivalent(want):
                    raise InvalidDataError(f"{self.name}: column {c.name!r} is in {have}; expected {c.unit}.")
                values = np.ma.filled(np.ma.asarray(out[c.name], dtype=float), np.nan)
                out[c.name] = (np.asarray(values, float) * u.Unit(have)).to_value(want)
                out[c.name].unit = want
        out.meta["schema"] = self.name
        return out

    def markdown(self) -> str:
        rows = ["| Column | Unit | Required | Meaning |", "|---|---|---|---|"]
        rows += [f"| `{c.name}` | {c.unit or '–'} | {'yes' if c.required else 'no'} | {c.doc} |" for c in self.columns]
        return "\n".join(rows)


SOURCE_SCHEMA = Schema("achird-radio-source-catalogue-v1", (
    Column("source_id", None, True, "Unique within the catalogue"),
    Column("ra", "deg", True, "ICRS right ascension"),
    Column("dec", "deg", True, "ICRS declination"),
    Column("e_ra", "arcsec", True, "1σ error in RA·cos(Dec): fit error only, no astrometric systematic"),
    Column("e_dec", "arcsec", True, "1σ error in declination: fit error only"),
    Column("peak_flux", "Jy / beam", True, "Fitted peak brightness"),
    Column("e_peak_flux", "Jy / beam", True, "1σ fit error, without the flux-scale uncertainty"),
    Column("total_flux", "Jy", True, "Integrated flux density"),
    Column("e_total_flux", "Jy", True, "1σ fit error, without the flux-scale uncertainty"),
    Column("maj", "arcsec", True, "Fitted major axis FWHM, convolved with the beam"),
    Column("min", "arcsec", True, "Fitted minor axis FWHM, convolved with the beam"),
    Column("pa", "deg", True, "Position angle, north through east"),
    Column("rms", "Jy / beam", True, "Local noise used for detection"),
    Column("freq", "MHz", True, "Reference frequency"),
    Column("e_maj", "arcsec", False, "1σ error"),
    Column("e_min", "arcsec", False, "1σ error"),
    Column("e_pa", "deg", False, "1σ error"),
    Column("dc_maj", "arcsec", False, "Deconvolved major axis FWHM; 0 if unresolved"),
    Column("dc_min", "arcsec", False, "Deconvolved minor axis FWHM; 0 if unresolved"),
    Column("dc_pa", "deg", False, "Deconvolved position angle"),
    Column("island_id", None, False, "Island the source belongs to"),
    Column("n_gauss", None, False, "Number of fitted Gaussians"),
    Column("flag", None, False, "Quality bit mask; see achird_radio.source_finding.catalog.QualityFlag"),
))


def require_array(name: str, a, ndim: int | None = None, shape: Iterable[int | None] | None = None,
                  finite: bool = False) -> np.ndarray:
    """Convert to an array and check its rank, shape (``None`` matches any length) and finiteness."""
    a = np.asarray(a)
    if ndim is not None and a.ndim != ndim:
        raise InvalidDataError(f"{name} must have {ndim} dimension(s), not {a.ndim} (shape {a.shape}).")
    if shape is not None:
        shape = tuple(shape)
        if len(shape) != a.ndim or any(s is not None and s != n for s, n in zip(shape, a.shape)):
            raise InvalidDataError(f"{name} has shape {a.shape}; expected {shape}.")
    if finite and not np.all(np.isfinite(a)):
        raise InvalidDataError(f"{name} contains {int(np.sum(~np.isfinite(a)))} non-finite value(s).")
    return a


def require_positive(**values: float) -> None:
    for name, v in values.items():
        if not (np.isfinite(v) and v > 0):
            raise InvalidDataError(f"{name} must be positive and finite, not {v!r}.")
