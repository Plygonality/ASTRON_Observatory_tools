"""LOFAR Surveys releases (https://lofar-surveys.org): cutouts, catalogues and release pages.

The cutout service covers LoTSS DR2 and DR3 at 6 and 20 arcsec. Catalogues come from the ASTRON VO. Large products, such as full
mosaics, visibilities, deep-field and high-resolution images, are listed on the release pages in :data:`RELEASES`.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.parse import quote, urlencode

from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.data_access import astron_vo, vo

SITE = "https://lofar-surveys.org"


@dataclass(frozen=True)
class Release:
    key: str
    title: str
    page: str
    freq_mhz: tuple[float, float]
    resolution_arcsec: tuple[float, ...]
    collection: str | None = None  # key in astron_vo.COLLECTIONS
    cutouts: bool = False
    reference: str = ""
    note: str = ""


RELEASES: dict[str, Release] = {r.key: r for r in (
    Release("lotss_dr3", "LoTSS DR3", f"{SITE}/dr3_release.html", (120, 168), (6, 20), "lotss_dr3", True, "Shimwell et al. 2026, doi:10.1051/0004-6361/202557749",
            "13 667 877 sources; median noise 92 µJy/beam; 1580 mosaics and 2551 fields in I, Q, U and V"),
    Release("lotss_dr2", "LoTSS DR2", f"{SITE}/dr2_release.html", (120, 168), (6, 20), "lotss_dr2", True, "Shimwell et al. 2022, A&A 659, A1"),
    Release("lotss_dr1", "LoTSS DR1", f"{SITE}/releases.html", (120, 168), (6,), "lotss_dr1", False, "Shimwell et al. 2019, A&A 622, A1", "HETDEX spring field, with optical identifications"),
    Release("deep_dr1", "LoTSS Deep Fields DR1", f"{SITE}/deepfields.html", (115, 177), (6,), None, False, "Tasse et al. 2021; Sabater et al. 2021, A&A 648",
            "ELAIS-N1, Boötes and Lockman Hole, with multi-wavelength value-added catalogues"),
    Release("deep_dr2", "LoTSS Deep Fields DR2", f"{SITE}/deepfields_dr2.html", (115, 177), (6,), None, False, "", "ELAIS-N1: 505 h, 10.7 µJy/beam, with images per epoch (fpack-compressed)"),
    Release("hr_en1", "LoTSS-HR ELAIS-N1 (international baselines)", f"{SITE}/hd-en1.html", (120, 168), (0.36, 0.58, 1.0), None, False, "de Jong et al. 2024"),
    Release("hr_bootes", "LoTSS-HR Boötes (international baselines)", f"{SITE}/hd-bootes.html", (120, 168), (0.3, 0.6), None, False, "", "May not be public yet"),
    Release("lolss", "LoLSS", f"{SITE}/releases.html", (42, 66), (15, 47), "lolss", False, "de Gasperin et al. 2021, 2023"),
    Release("lolss_bootes", "LBA Boötes deep field", f"{SITE}/deepfields_lba_bootes.html", (34, 75), (15,), None, False, "Williams et al. 2021"),
    Release("lodess", "LoDeSS decametre survey", f"{SITE}/releases.html", (14, 30), (45,), None, False, "Groeneveld et al. 2024",
            "The location of the data products has not been confirmed; start at the release page"),
)}


def get(key: str) -> Release:
    if key not in RELEASES:
        raise InvalidDataError(f"Unknown release {key!r}; available: {sorted(RELEASES)}.")
    return RELEASES[key]


def cutout_url(target: Any, size_arcmin: float, release: str = "lotss_dr3", low_resolution: bool = False) -> str:
    """Address of a FITS cutout. ``low_resolution`` selects the 20 arcsec images instead of the 6 arcsec ones."""
    r = get(release)
    if not r.cutouts:
        raise InvalidDataError(f"{r.title} has no cutout service. See {r.page}.")
    if not 0 < size_arcmin <= 60:
        raise InvalidDataError("Choose a cutout size of up to 60 arcmin. Larger fields run off the edge of a mosaic; download the mosaics instead.")
    p = vo.resolve_target(target)
    pos = f"{p.ra.to_string(unit='hourangle', sep=':', precision=3, pad=True)} {p.dec.to_string(unit='deg', sep=':', precision=2, pad=True, alwayssign=True)}"
    return f"{SITE}/{release.split('_')[1]}{'-low' if low_resolution else ''}-cutout.fits?" + urlencode({"pos": pos, "size": f"{size_arcmin:g}"}, quote_via=quote)


def cutout(target: Any, size_arcmin: float, dest: str | Path, release: str = "lotss_dr3", low_resolution: bool = False, session: Any = None) -> Path:
    """Download a FITS cutout and check that it is one. The service reports positions without data as an error page."""
    from achird_radio.data_access.retrieve import fetch

    p = vo.resolve_target(target)
    name = f"{release}{'_20asec' if low_resolution else '_6asec'}_{p.ra.deg:.4f}{p.dec.deg:+.4f}_{size_arcmin:g}arcmin.fits"
    url = cutout_url(p, size_arcmin, release, low_resolution)
    return Path(fetch(url, dest, archive="lofar_surveys", filename=name, session=session).path)


def catalog(target: Any, radius_deg: float, release: str = "lotss_dr3", **kw: Any) -> Table:
    r = get(release)
    if not r.collection:
        raise InvalidDataError(f"{r.title} has no catalogue in the ASTRON VO. Download it from {r.page}.")
    return astron_vo.catalog(r.collection, target, radius_deg, **kw)
