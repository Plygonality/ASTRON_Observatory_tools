"""Astrometric offsets between two catalogues."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.source_finding.catalog import coords, match


@dataclass
class Offset:
    dra: float  # arcsec, second catalogue minus first, times cos(Dec)
    ddec: float
    e_dra: float
    e_ddec: float
    scatter_ra: float  # robust standard deviation of single sources
    scatter_dec: float
    n: int
    expected_false: float


def offset(a: Table, b: Table, radius_arcsec: float, n_boot: int = 500, seed: int = 0) -> Offset:
    """Median offset of ``b`` relative to ``a`` with bootstrap errors. Use compact, isolated sources; extended ones have physical offsets."""
    m = match(a, b, radius_arcsec, max(120.0, 4 * radius_arcsec))
    if len(m) < 10:
        raise InvalidDataError(f"Only {len(m)} matches; an offset needs at least 10.")
    d = np.array([x.arcsec for x in coords(a)[np.asarray(m["index_a"])].spherical_offsets_to(coords(b)[np.asarray(m["index_b"])])]).T
    med = np.median(d, 0)
    r = np.random.default_rng(seed)
    bt = np.std([np.median(d[r.integers(0, len(d), len(d))], 0) for _ in range(n_boot)], 0, ddof=1)
    sc = 1.4826 * np.median(np.abs(d - med), 0)
    return Offset(*map(float, (*med, *bt, *sc)), len(m), float(m.meta["expected_false"]))


def apply(t: Table, o: Offset) -> Table:
    """Shift the first catalogue onto the frame of the second one."""
    c = coords(t).spherical_offsets_by(o.dra * u.arcsec, o.ddec * u.arcsec)
    out = t.copy()
    un = [getattr(t[k], "unit", None) for k in ("ra", "dec")]
    out["ra"], out["dec"] = c.ra.deg, c.dec.deg
    for k, x in zip(("ra", "dec"), un):
        if x is not None:
            out[k].unit = x
    out.meta["astrometric_shift_arcsec"] = (o.dra, o.ddec)
    return out
