"""Euclid adapter (VIS and NISP image products from the ESA Euclid archive).

Two layouts are handled:

1. **MER mosaics** (tile products), delivered as *separate files* per plane,
   e.g. ``EUC_MER_BGSUB-MOSAIC-VIS_TILE<id>-...fits`` with companions
   ``EUC_MER_MOSAIC-VIS-RMS_TILE<id>-...fits`` and
   ``EUC_MER_MOSAIC-VIS-FLAG_TILE<id>-...fits``. Companions are found in the
   same folder by replacing the product token; each one found is recorded.
2. **Calibrated multi-extension frames** whose extensions are named
   ``<CCD>.SCI``, ``<CCD>.RMS``, ``<CCD>.FLG`` (select with ``ccd=``).

RMS planes are 1-sigma uncertainties. Flag planes are attached **without** a
flag dictionary: ASTRON does not yet carry a verified Euclid flag table, so the
bits are treated as opaque (any nonzero bit excludes the pixel by default).
Units come from ``BUNIT`` only.

Status: EXPERIMENTAL. The layouts follow the public Euclid Q1 product
descriptions; the adapter has been exercised on files constructed to that
layout, not on archive downloads in CI.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

from astron.adapters import fits_common as fc
from astron.adapters import reference
from astron.adapters.base import ObservatoryAdapter, register
from astron.adapters.generic_fits import build_image_observation
from astron.core.errors import UnsupportedProductError
from astron.core.vocabulary import ImplementationStatus
from astron.models.observation import SourcedValue


def _companion(path: Path, token: str) -> Path | None:
    match = re.search(r"TILE(\d+)", path.name)
    if not match:
        return None
    band = "VIS" if "VIS" in path.name.upper() else None
    if band is None:
        nisp = re.search(r"NIR-([YJH])", path.name.upper())
        band = f"NIR-{nisp.group(1)}" if nisp else None
    if band is None:
        return None
    pattern = f"EUC_MER_MOSAIC-{band}-{token}_TILE{match.group(1)}*"
    hits = sorted(path.parent.glob(pattern)) + sorted(path.parent.glob(pattern + ".gz"))
    return hits[0] if hits else None


class _Plane:
    def __init__(self, data, header):
        self.data = data
        self.header = header


def _load_companion(path: Path | None):
    """Copy the first image plane of a companion file and return (plane, sha256)."""
    if path is None:
        return None, None
    with fc.open_fits(path) as (hdul, sha, _nbytes):
        hdu = fc.first_image_hdu(hdul, 2)
        if hdu is None:
            return None, sha
        return _Plane(hdu.data.copy(), hdu.header.copy()), sha


class EuclidAdapter(ObservatoryAdapter):
    name = "euclid"
    observatory = "Euclid"
    status = ImplementationStatus.EXPERIMENTAL
    supported_products = "MER background-subtracted mosaics with RMS/FLAG companions; multi-extension calibrated frames."
    limitations = (
        "Flag bits are opaque (no verified Euclid flag dictionary yet).",
        "Not exercised on real archive downloads in CI.",
        "Source catalogues (MER FINAL catalogue) are read through the crossmatch layer as tables, not here.",
    )

    def identify(self, path: Path) -> float:
        header = fc.primary_header(path)
        if header is None:
            return 0.0
        tel = str(header.get("TELESCOP", "")).upper()
        if "EUCLID" in tel or path.name.upper().startswith("EUC_"):
            return 0.9
        return 0.0

    def open(self, path: Path, ccd: str | None = None, **options: Any):
        with fc.open_fits(path) as (hdul, sha, nbytes):
            primary = hdul[0].header
            sci_names = [str(h.header.get("EXTNAME", "")) for h in hdul if str(h.header.get("EXTNAME", "")).upper().endswith(".SCI")]
            if sci_names:
                name = f"{ccd}.SCI" if ccd else sci_names[0]
                prefix = name[: -len(".SCI")]
                sci = fc.find_hdu(hdul, name)
                if sci is None:
                    raise UnsupportedProductError(f"{path.name}: no extension {name}. Available: {sci_names}.")
                return self._build(path, sha, nbytes, primary, sci, fc.find_hdu(hdul, prefix + ".RMS"),
                                   fc.find_hdu(hdul, prefix + ".FLG"), {"ccd": prefix, "layout": "multi-extension frame"})
            sci = fc.first_image_hdu(hdul, 2)
            if sci is None:
                raise UnsupportedProductError(f"{path.name}: no 2-D image.")
            rms_path, flag_path = _companion(path, "RMS"), _companion(path, "FLAG")
            rms_hdu, rms_sha = _load_companion(rms_path)
            flag_hdu, flag_sha = _load_companion(flag_path)
            meta = {"layout": "MER mosaic", "rms_file": str(rms_path) if rms_path else None,
                    "rms_sha256": rms_sha, "flag_file": str(flag_path) if flag_path else None,
                    "flag_sha256": flag_sha}
            return self._build(path, sha, nbytes, primary, sci, rms_hdu, flag_hdu, meta)

    def _build(self, path, sha, nbytes, primary, sci, rms, flg, meta):
        band = fc.first([primary, sci.header], "FILTER", "BAND", "INSTRUME")
        is_vis = "VIS" in str(band or path.name).upper()
        return build_image_observation(
            path, sha256=sha, nbytes=nbytes, science_hdu=sci, adapter=self, observatory=self.observatory,
            primary=primary, err_hdu=rms, err_type="STDDEV", dq_hdu=flg, dq_dictionary=None,
            instrument="VIS" if is_vis else "NISP", filter_name=band,
            observation_id=fc.first([primary, sci.header], "OBS_ID", "TILEID", "PTGID"),
            product_level="MER" if meta.get("layout") == "MER mosaic" else "calibrated frame",
            product_type=meta.get("layout"),
            psf_fwhm_arcsec=SourcedValue(reference.EUCLID_VIS_FWHM_ARCSEC, "Euclid VIS requirement-level PSF FWHM (approximate)") if is_vis else SourcedValue(None),
            metadata=meta,
        )


register(EuclidAdapter())
