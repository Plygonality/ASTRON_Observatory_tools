"""Archive search: MAST (astroquery) and IVOA ObsCore TAP services.

Implementation status (see docs/observatories.md):

=========  ======================================  ==============================================
Archive    Method                                  Status
=========  ======================================  ==============================================
MAST       astroquery.mast Observations             IMPLEMENTED (Roman, JWST, HST, TESS, Kepler, …)
ESO        ObsCore TAP  archive.eso.org/tap_obs     EXPERIMENTAL (not exercised live in development)
ALMA       ObsCore TAP  almascience.org/tap         EXPERIMENTAL; access_url is usually DataLink
CADC       ObsCore TAP  (argus)                     EXPERIMENTAL
IRSA       TAP; catalogue/image services            EXPERIMENTAL
HEASARC    TAP                                      EXPERIMENTAL
Euclid     ESA Euclid archive TAP (Q1 and later)    EXPERIMENTAL; table names vary between releases
Rubin      Rubin Science Platform (token needed)    PLANNED: requires a user's RSP account
=========  ======================================  ==============================================

Search results are plain tables. Nothing is downloaded during a search.
Proprietary products (``dataRights`` / ``data_rights`` not PUBLIC) are
flagged; downloading them needs the user's own token and ACHIRD never tries to
circumvent access controls.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Any

import pandas as pd

from achird.core.errors import ArchiveError, OptionalDependencyError

logger = logging.getLogger(__name__)
MAST_DOWNLOAD = "https://mast.stsci.edu/api/v0.1/Download/file?uri="


@dataclass(frozen=True)
class ArchiveInfo:
    key: str
    name: str
    method: str
    url: str | None
    status: str
    note: str = ""


ARCHIVES = {a.key: a for a in (
    ArchiveInfo("mast", "MAST (STScI)", "astroquery.mast", "https://mast.stsci.edu", "IMPLEMENTED",
                "Roman, JWST, HST, TESS, Kepler/K2, GALEX, Pan-STARRS images."),
    ArchiveInfo("eso", "ESO Science Archive", "obscore_tap", "https://archive.eso.org/tap_obs", "EXPERIMENTAL",
                "Phase 3 science products (SDP spectra, images, cubes)."),
    ArchiveInfo("alma", "ALMA Science Archive", "obscore_tap", "https://almascience.org/tap", "EXPERIMENTAL",
                "access_url points to DataLink; products are delivered as tar files of FITS images/cubes."),
    ArchiveInfo("cadc", "CADC", "obscore_tap", "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus", "EXPERIMENTAL",
                "CFHT, JCMT, Gemini, HST mirror and more."),
    ArchiveInfo("irsa", "IRSA", "obscore_tap", "https://irsa.ipac.caltech.edu/TAP", "EXPERIMENTAL",
                "Spitzer, WISE, 2MASS, ZTF image metadata."),
    ArchiveInfo("heasarc", "HEASARC", "obscore_tap", "https://heasarc.gsfc.nasa.gov/xamin/vo/tap", "EXPERIMENTAL",
                "High-energy missions."),
    ArchiveInfo("euclid", "ESA Euclid Archive", "obscore_tap", "https://eas.esac.esa.int/tap-server/tap", "EXPERIMENTAL",
                "Public data releases (Q1 onwards). Table names differ between releases."),
    ArchiveInfo("rubin", "Rubin Science Platform", "rsp", "https://data.lsst.cloud", "PLANNED",
                "Requires a Rubin data-rights account and token (RUBIN_RSP_TOKEN)."),
)}

MISSION_COLLECTIONS = {"roman": "Roman", "jwst": "JWST", "hst": "HST", "hubble": "HST", "tess": "TESS",
                       "kepler": "Kepler", "k2": "K2", "galex": "GALEX", "ps1": "PS1"}


def _mast():
    try:
        from astroquery.mast import Observations
    except ImportError as exc:
        raise OptionalDependencyError("astroquery", "archives", "MAST searches") from exc
    return Observations


def mast_search(ra: float, dec: float, radius_arcmin: float = 2.0, missions=("JWST", "HST"),
                product_type: str | None = "image", calib_level=(2, 3), science_only: bool = True,
                max_results: int = 500, observations=None) -> pd.DataFrame:
    """Observations at a position. ``observations`` lets tests inject a fake ``Observations`` class."""
    from astropy import units as u
    from astropy.coordinates import SkyCoord

    obs_api = observations or _mast()
    collections = [MISSION_COLLECTIONS.get(m.lower(), m) for m in missions]
    crit: dict[str, Any] = {"coordinates": SkyCoord(ra, dec, unit="deg"), "radius": radius_arcmin * u.arcmin,
                            "obs_collection": collections}
    if product_type:
        crit["dataproduct_type"] = [product_type]
    if calib_level:
        crit["calib_level"] = list(calib_level)
    if science_only:
        crit["intentType"] = "science"
    table = obs_api.query_criteria(**crit)
    df = table.to_pandas() if hasattr(table, "to_pandas") else pd.DataFrame(table)
    if len(df) > max_results:
        logger.warning("%d observations found; keeping the first %d.", len(df), max_results)
        df = df.head(max_results)
    keep = [c for c in ("obsid", "obs_collection", "instrument_name", "filters", "target_name", "s_ra", "s_dec",
                        "t_min", "t_exptime", "calib_level", "dataproduct_type", "obs_id", "dataRights", "proposal_id")
            if c in df]
    out = df[keep].copy()
    if "dataRights" in out:
        out["public"] = out["dataRights"].astype(str).str.upper().eq("PUBLIC")
    return out


def mast_products(obsids, product_subgroups=("CAL", "I2D", "CRF", "FLT", "FLC", "DRZ", "DRC", "LC", "TP", "X1D", "S3D"),
                  science_only: bool = True, observations=None) -> pd.DataFrame:
    """Downloadable science products for MAST observation IDs, with download URLs."""
    obs_api = observations or _mast()
    products = obs_api.get_product_list([str(o) for o in obsids])
    if science_only or product_subgroups:
        kw: dict[str, Any] = {}
        if science_only:
            kw["productType"] = ["SCIENCE"]
        if product_subgroups:
            kw["productSubGroupDescription"] = list(product_subgroups)
        products = obs_api.filter_products(products, **kw)
    df = products.to_pandas() if hasattr(products, "to_pandas") else pd.DataFrame(products)
    if df.empty:
        return df
    df["download_url"] = MAST_DOWNLOAD + df["dataURI"].astype(str)
    if "dataRights" in df:
        df["public"] = df["dataRights"].astype(str).str.upper().eq("PUBLIC")
    keep = [c for c in ("obsID", "obs_id", "productFilename", "productSubGroupDescription", "calib_level", "size",
                        "dataRights", "public", "dataURI", "download_url", "description") if c in df]
    return df[keep]


def obscore_search(archive: str, ra: float, dec: float, radius_deg: float = 0.05,
                   dataproduct_type: str | None = None, calib_level_min: int | None = 2,
                   extra_where: str | None = None, maxrec: int = 500, tap_service=None) -> pd.DataFrame:
    """Cone search of an IVOA ObsCore table (ESO, ALMA, CADC, IRSA, HEASARC, Euclid)."""
    info = ARCHIVES.get(archive)
    if info is None or info.method != "obscore_tap":
        raise ArchiveError(f"{archive!r} has no ObsCore TAP service in ACHIRD; known: "
                           f"{[k for k, a in ARCHIVES.items() if a.method == 'obscore_tap']}")
    for name, value in (("ra", ra), ("dec", dec), ("radius_deg", radius_deg)):
        if not isinstance(value, (int, float)):
            raise ArchiveError(f"{name} must be a number.")
    where = [f"CONTAINS(POINT('ICRS', s_ra, s_dec), CIRCLE('ICRS', {float(ra)}, {float(dec)}, {float(radius_deg)})) = 1"]
    if dataproduct_type:
        if not dataproduct_type.isalnum():
            raise ArchiveError("dataproduct_type must be alphanumeric.")
        where.append(f"dataproduct_type = '{dataproduct_type}'")
    if calib_level_min is not None:
        where.append(f"calib_level >= {int(calib_level_min)}")
    if extra_where:
        where.append(f"({extra_where})")
    query = f"SELECT TOP {int(maxrec)} * FROM ivoa.obscore WHERE " + " AND ".join(where)
    if tap_service is None:
        try:
            import pyvo
        except ImportError as exc:
            raise OptionalDependencyError("pyvo", "archives", "TAP archive searches") from exc
        tap_service = pyvo.dal.TAPService(info.url)
    logger.info("TAP %s: %s", info.url, query)
    result = tap_service.search(query, maxrec=maxrec)
    table = result.to_table() if hasattr(result, "to_table") else result
    df = table.to_pandas() if hasattr(table, "to_pandas") else pd.DataFrame(table)
    keep = [c for c in ("obs_id", "obs_collection", "facility_name", "instrument_name", "dataproduct_type",
                        "calib_level", "target_name", "s_ra", "s_dec", "t_min", "t_exptime", "em_min", "em_max",
                        "access_url", "access_format", "access_estsize", "obs_publisher_did", "data_rights",
                        "obs_release_date") if c in df]
    out = df[keep].copy()
    out.attrs["query"] = query
    out.attrs["service"] = info.url
    if "data_rights" in out:
        out["public"] = out["data_rights"].astype(str).str.lower().isin(["public", ""])
    if "access_format" in out:
        out["needs_datalink"] = out["access_format"].astype(str).str.contains("datalink", case=False)
    return out


def resolve_datalink(access_url: str, semantics: str = "#this") -> list[dict[str, Any]]:
    """Resolve a DataLink URL into direct file links (ALMA and others). EXPERIMENTAL."""
    try:
        from pyvo.dal.adhoc import DatalinkResults
    except ImportError as exc:
        raise OptionalDependencyError("pyvo", "archives", "DataLink resolution") from exc
    links = DatalinkResults.from_result_url(access_url)
    out = []
    for row in links:
        if semantics and str(row.get("semantics")) != semantics:
            continue
        out.append({"url": str(row.get("access_url")), "content_type": str(row.get("content_type")),
                    "content_length": row.get("content_length"), "description": str(row.get("description"))})
    return out


def archive_status() -> pd.DataFrame:
    return pd.DataFrame([a.__dict__ for a in ARCHIVES.values()])
