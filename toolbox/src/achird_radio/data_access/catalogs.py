"""Survey catalogues from VizieR, IRSA, SDSS, SIMBAD and NED.

Astrometry and matching settings of the common catalogues (Gaia, 2MASS, WISE, PS1, SDSS, NVSS, FIRST, ROSAT) are already defined in
:mod:`achird.crossmatch.catalogs`. This module adds radio catalogues and a plain cone search on any table.

The table and column names of TGSS, WENSS, VLSSr, RACS-low and GLEAM in :data:`RADIO` were entered without access to VizieR and have not been checked. A wrong name gives an
error that lists the columns that do exist, not a wrong flux.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from achird.crossmatch.catalogs import CATALOGS
from astropy import units as u
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.data_access import vo
from achird_radio.data_access.tap import TapClient


@dataclass(frozen=True)
class RadioCatalog:
    key: str
    title: str
    vizier: str
    freq_mhz: float
    flux_col: str
    err_col: str
    unit: str
    beam_arcsec: float
    flux_scale_error: float  # fractional
    reference: str


RADIO = {c.key: c for c in (
    RadioCatalog("nvss", "NVSS", "VIII/65/nvss", 1400.0, "S1.4", "e_S1.4", "mJy", 45.0, 0.03, "Condon et al. 1998"),
    RadioCatalog("first", "FIRST", "VIII/92/first14", 1400.0, "Fint", "Rms", "mJy", 5.4, 0.05, "Helfand et al. 2015"),
    RadioCatalog("tgss", "TGSS ADR1", "J/A+A/598/A78/table3", 147.5, "Stotal", "e_Stotal", "mJy", 25.0, 0.10, "Intema et al. 2017"),
    RadioCatalog("wenss", "WENSS", "VIII/62A/wenss", 325.0, "Sint", "Nse", "mJy", 54.0, 0.06, "Rengelink et al. 1997 (WSRT)"),
    RadioCatalog("vlssr", "VLSSr", "VIII/97/catalog", 73.8, "Sp", "e_Sp", "Jy", 75.0, 0.12, "Lane et al. 2014"),
    RadioCatalog("racs_low", "RACS-low", "J/other/PASA/38.58/gausscut", 887.5, "Ftot", "e_Ftot", "mJy", 25.0, 0.08, "Hale et al. 2021"),
    RadioCatalog("gleam", "GLEAM", "VIII/100/gleamegc", 200.0, "Fintwide", "e_Fintwide", "Jy", 120.0, 0.08, "Hurley-Walker et al. 2017"),
)}


def vizier(table: str, target: Any, radius_deg: float, *, columns: list[str] | None = None, tap: TapClient | None = None,
           ra_col: str = "RAJ2000", dec_col: str = "DEJ2000", **kw: Any) -> Table:
    """Cone search on any VizieR table with decimal positions, for example ``"II/246/out"``."""
    p = vo.resolve_target(target)
    return (tap or TapClient("vizier")).cone(f'"{table}"', p.ra.deg, p.dec.deg, radius_deg, ra_col=ra_col, dec_col=dec_col, columns=columns, **kw)


def survey(key: str, target: Any, radius_deg: float, **kw: Any) -> Table:
    """A radio catalogue from :data:`RADIO`, or an optical, infrared or X-ray one from ``achird.crossmatch``."""
    if key in RADIO:
        t = vizier(RADIO[key].vizier, target, radius_deg, **kw)
        t.meta["catalogue"] = RADIO[key].title
        return t
    if key in CATALOGS and CATALOGS[key].service == "vizier":
        c = CATALOGS[key]
        return vizier(c.catalog_id, target, radius_deg, ra_col=c.ra_cols[0], dec_col=c.dec_cols[0], **kw)
    raise InvalidDataError(f"Unknown survey {key!r}; available: {sorted(set(RADIO) | {k for k, c in CATALOGS.items() if c.service == 'vizier'})}.")


def radio_fluxes(t: Table, key: str) -> Table:
    """``ra``, ``dec``, ``total_flux``, ``e_total_flux`` (Jy) and ``freq`` (MHz) from a table made by :func:`survey` for one of the :data:`RADIO` catalogues."""
    c = RADIO[key]
    missing = [x for x in ("RAJ2000", "DEJ2000", c.flux_col, c.err_col) if x not in t.colnames]
    if missing:
        raise InvalidDataError(f"{c.title}: columns {missing} are missing; the table has {t.colnames}.")
    out = Table(meta={"catalogue": c.title, "beam_arcsec": c.beam_arcsec, "flux_scale_error": c.flux_scale_error, "reference": c.reference})
    for name, col, unit, default in (("ra", "RAJ2000", u.deg, u.deg), ("dec", "DEJ2000", u.deg, u.deg), ("total_flux", c.flux_col, u.Jy, u.Unit(c.unit)), ("e_total_flux", c.err_col, u.Jy, u.Unit(c.unit))):
        have = u.Unit(str(t[col].unit).replace("/beam", "")) if t[col].unit is not None else default
        out[name] = np.ma.filled(np.ma.asarray(t[col], float), np.nan) * have.to(unit)
        out[name].unit = unit
    out["freq"] = np.full(len(t), c.freq_mhz)
    out["freq"].unit = u.MHz
    return out


def irsa(table: str, target: Any, radius_deg: float, *, tap: TapClient | None = None, **kw: Any) -> Table:
    """Cone search on an IRSA catalogue, for example ``allwise_p3as_psd``."""
    p = vo.resolve_target(target)
    return (tap or TapClient("irsa")).cone(table, p.ra.deg, p.dec.deg, radius_deg, **kw)


def simbad(target: Any, radius_deg: float, *, tap: TapClient | None = None, **kw: Any) -> Table:
    p = vo.resolve_target(target)
    return (tap or TapClient("simbad")).cone("basic", p.ra.deg, p.dec.deg, radius_deg, columns=["main_id", "ra", "dec", "otype", "rvz_redshift"], **kw)


def ned(target: Any, radius_deg: float, *, tap: TapClient | None = None, **kw: Any) -> Table:
    p = vo.resolve_target(target)
    return (tap or TapClient("ned")).cone("NEDTAP.objdir", p.ra.deg, p.dec.deg, radius_deg, **kw)
