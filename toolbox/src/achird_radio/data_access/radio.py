"""Radio archives outside ASTRON: NRAO, ALMA, CASDA, ATOA, MeerKAT, GMRT and e-MERLIN."""

from __future__ import annotations

import re
from collections.abc import Iterable
from pathlib import Path
from typing import Any
from urllib.parse import parse_qs, urlparse

import numpy as np
from astropy.table import Table

from achird_radio.core.errors import ArchiveError, AuthenticationRequired, InvalidDataError, need
from achird_radio.data_access import registry, vo
from achird_radio.data_access.retrieve import BulkResult, Item, fetch_all
from achird_radio.data_access.tap import TapClient, adql_string, cone, obscore_query, select

# ---- NRAO

def nrao_search(target: Any, radius_deg: float = 0.1, instrument: str | None = "VLA", *, tap: TapClient | None = None, top: int = 2000, **kw: Any) -> Table:
    """Observations in the NRAO archive. ``instrument`` is VLA, VLBA, GBT or ALMA.

    ``access_url`` leads to the portal; raw data are requested there and delivered by e-mail. VLA data come as SDM-BDF
    (:func:`achird_radio.core.convert.asdm_to_ms`). VLBA data come as FITS-IDI (:func:`achird_radio.core.convert.fitsidi_to_ms`), not as a Measurement Set.
    """
    p = vo.resolve_target(target)
    a = registry.get("nrao")
    q = obscore_query(a, p.ra.deg, p.dec.deg, radius_deg, instrument=instrument, top=top)
    return (tap or TapClient("nrao")).query(q, allow_truncated=True, **kw)


# ---- ALMA: project > scheduling block > group OUS > member OUS (MOUS) > execution block (EB)

_UID = re.compile(r"^uid://A[0-9A-Fa-f]+/X[0-9A-Fa-f]+/X[0-9A-Fa-f]+$")


def alma_uid(uid: str) -> str:
    """Normalise a UID: ``uid___A001_X1_Xb`` becomes ``uid://A001/X1/Xb``."""
    s = uid.strip()
    if s.startswith("uid___"):
        s = "uid://" + s[6:].replace("_", "/")
    if not _UID.match(s):
        raise InvalidDataError(f"{uid!r} is not an ALMA UID such as uid://A001/X1234/Xab.")
    return s


def alma_search(target: Any = None, radius_deg: float = 0.05, *, mous: str | None = None, project: str | None = None, band: int | None = None, public: bool = True,
                science: bool = True, freq_ghz: float | None = None, tap: TapClient | None = None, **kw: Any) -> Table:
    """Search the ALMA archive. One row is one spectral window of one source in one MOUS."""
    a = registry.get("alma")
    w = []
    if target is not None:
        p = vo.resolve_target(target)
        w.append(cone(p.ra.deg, p.dec.deg, radius_deg, "s_ra", "s_dec"))
    if mous:
        w.append(f"member_ous_uid = {adql_string(alma_uid(mous))}")
    if project:
        w.append(f"proposal_id = {adql_string(project)}")
    if not w:
        raise InvalidDataError("Give a target, a MOUS or a project.")
    if band is not None:
        if not 1 <= int(band) <= 10:
            raise InvalidDataError("ALMA has bands 1 to 10.")
        w.append(f"band_list LIKE '%{int(band)}%'" if int(band) != 1 else "(band_list = '1' OR band_list LIKE '1 %' OR band_list LIKE '% 1' OR band_list LIKE '% 1 %')")
    if public:
        w.append("data_rights = 'Public'")
    if science:
        w.append("science_observation = 'T'")
    if freq_ghz:
        lam = 0.299792458 / float(freq_ghz)
        w.append(f"em_min <= {lam!r} AND em_max >= {lam!r}")
    return (tap or TapClient("alma")).query(select(a.obscore, None, w), **kw)


def alma_mous(table: Table) -> Table:
    """Summarise a search per MOUS: the unit that ALMA calibrates, images and delivers together."""
    need_cols = {"member_ous_uid", "target_name", "band_list"}
    if not need_cols <= set(table.colnames):
        raise InvalidDataError(f"This is not an ALMA search result; missing {sorted(need_cols - set(table.colnames))}.")
    rows = []
    for uid in dict.fromkeys(str(x) for x in table["member_ous_uid"]):
        s = table[np.array([str(x) == uid for x in table["member_ous_uid"]])]
        ebs = {str(x) for x in s["asdm_uid"]} if "asdm_uid" in s.colnames else set()
        get = lambda c, f: float(f(np.ma.filled(np.ma.asarray(s[c], float), np.nan))) if c in s.colnames else np.nan  # noqa: B023, E731
        rows.append((uid, ",".join(sorted({str(x) for x in s["target_name"]})), ",".join(sorted({str(x) for x in s["band_list"]})), len(ebs), len(s),
                     get("spatial_resolution", np.nanmin), get("sensitivity_10kms", np.nanmin)))
    return Table(rows=rows or None, names=("member_ous_uid", "targets", "bands", "n_eb", "n_spw_rows", "resolution_arcsec", "sensitivity_10kms_mjy"),
                 dtype=("U64", "U512", "U32", "i4", "i4", "f8", "f8"))


def alma_files(mous: str, kind: str = "product", client: Any = None) -> Table:
    """Files of a MOUS from DataLink. ``kind``: product (FITS images), raw (ASDMs), auxiliary (scripts, calibration tables) or all.

    Products are single FITS files, including images of the calibrators. The archive also offers them together in a tar file; ``product`` leaves that out unless the archive lists no
    single files, as for some old projects. ``all`` lists both.
    """
    if client is None:
        client = need("astroquery.alma", purpose="ALMA data links").Alma()
        client.archive_url = "https://almascience.eso.org"  # the European node, as in the registry
    t = client.get_data_info(alma_uid(mous), expand_tarfiles=True)
    if t is None or len(t) == 0:
        raise ArchiveError(f"ALMA lists no files for {mous}.")
    name = np.array([str(x).lower().rsplit("/", 1)[-1] for x in t["access_url"]])
    cls = np.array(["raw" if ".asdm.sdm" in n else "auxiliary" if "auxiliary" in n or "readme" in n else "product" if n.endswith((".fits", ".fits.gz", ".tar", ".tgz")) else "other"
                    for n in name])
    t["file_class"] = cls
    if kind == "all":
        return t
    if kind not in ("product", "raw", "auxiliary"):
        raise InvalidDataError("kind must be product, raw, auxiliary or all.")
    keep = cls == kind
    if kind == "product":
        fits = np.array([".fits" in n for n in name])
        if np.any(keep & fits):
            keep &= fits
    return t[keep]


def alma_download(files: Table, dest: str | Path, **kw: Any) -> BulkResult:
    size = files["content_length"] if "content_length" in files.colnames else [None] * len(files)
    return fetch_all([Item(str(u), size=int(s) if s is not None and s is not np.ma.masked and float(s) > 0 else None) for u, s in zip(files["access_url"], size) if str(u)],
                     dest, archive="alma", **kw)


# ---- CSIRO

def casda_search(target: Any, radius_deg: float = 0.2, *, product: str | None = None, released_only: bool = True, tap: TapClient | None = None, top: int = 5000, **kw: Any) -> Table:
    """ASKAP products in CASDA."""
    p = vo.resolve_target(target)
    t = (tap or TapClient("casda")).query(obscore_query(registry.get("casda"), p.ra.deg, p.dec.deg, radius_deg, product=product, top=top), allow_truncated=True, **kw)
    if released_only and "obs_release_date" in t.colnames and len(t):
        from astropy.time import Time

        now = Time.now().isot
        t = t[np.array([bool(str(x).strip()) and str(x) not in ("--", "nan") and str(x) <= now for x in t["obs_release_date"]])]
    return t


def casda_download(table: Table, dest: str | Path, username: str | None = None, client: Any = None) -> list[str]:
    """Stage and download CASDA files with an OPAL account. The password is asked for by astroquery and not stored here."""
    c = client or need("astroquery.casda", purpose="CASDA downloads").Casda()
    if client is None:
        if not username:
            raise AuthenticationRequired("CASDA needs an OPAL account for every download, also of public data. Pass username=...")
        c.login(username=username)
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    return c.download_files(c.stage_data(table), savedir=str(dest))


def atoa_search(target: Any, radius_deg: float = 0.2, *, tap: TapClient | None = None, top: int = 5000, **kw: Any) -> Table:
    """ATCA, Parkes and Mopra observations. The archive is moving to CASDA; if this service is gone, use :func:`casda_search`."""
    p = vo.resolve_target(target)
    return (tap or TapClient("atoa")).query(obscore_query(registry.get("atoa"), p.ra.deg, p.dec.deg, radius_deg, top=top), allow_truncated=True, **kw)


# ---- MeerKAT

def meerkat_open(rdb_url: str, **kw: Any):
    """Open a MeerKAT observation with katdal, from the tokenised link that the archive portal copies to the clipboard.

    Without a fast connection to South Africa, have the archive convert the observation to a Measurement Set instead, as SARAO advises.
    """
    u = urlparse(rdb_url)
    if u.scheme != "https" or not (u.hostname or "").endswith((".kat.ac.za", ".sarao.ac.za")) or ".rdb" not in u.path:
        raise InvalidDataError("Expected a link of the form https://archive-gw-1.kat.ac.za/<id>/<id>_sdp_l0.full.rdb?token=...")
    if "token" not in parse_qs(u.query):
        raise AuthenticationRequired("The link has no token. Log in at https://archive.sarao.ac.za and copy the link of the observation again.")
    return need("katdal", purpose="MeerKAT data (pip install katdal)").open(rdb_url, **kw)


def portal(archive: str) -> str:
    """How to get data from an archive that has no programmatic interface."""
    a = registry.get(archive)
    return f"{a.name}: {a.portal}\n{a.note}\nAccess: {a.auth}"


def visibilities_to_ms(files: Iterable[str | Path], ms: str | Path) -> Path:
    """Convert downloaded visibilities to a Measurement Set, choosing the converter from the kind of file."""
    from achird_radio.core import convert

    fs = [Path(f) for f in files]
    if not fs:
        raise InvalidDataError("No files were given.")
    if len(fs) == 1 and (fs[0] / "ASDM.xml").exists():
        return convert.asdm_to_ms(fs[0], ms)
    if all(f.name.lower().endswith((".idifits", ".idi")) for f in fs):
        return convert.fitsidi_to_ms(list(fs), ms)
    if len(fs) == 1 and fs[0].name.lower().endswith((".uvfits", ".uvf", ".fits")):
        return convert.uvfits_to_ms(fs[0], ms)
    raise InvalidDataError(f"Cannot tell how to convert {[f.name for f in fs]}. Expected an ASDM directory, FITS-IDI files or one UVFITS file.")
