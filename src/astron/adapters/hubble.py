"""Hubble Space Telescope adapter (ACS, WFC3; calibrated MEF from MAST).

* ``*_flt.fits`` / ``*_flc.fits``: calibrated, per-chip ``SCI``/``ERR``/``DQ``
  with ``EXTVER`` 1, 2 (UVIS/WFC have two chips). Choose the chip with
  ``chip=`` (default 1); the choice is recorded. ``flc`` files are CTE-corrected.
* ``*_drz.fits`` / ``*_drc.fits``: drizzled ``SCI`` with ``WHT`` and ``CTX``.
  Drizzled products have **no ERR and no DQ**. ``WHT`` is a drizzle weight
  map whose meaning depends on ``final_wht_type`` (often exposure time), so it
  is stored as an extra plane and **not** used as an inverse variance.

Rejected: ``_raw``, ``_ima`` (IR intermediate MultiAccum), ``_spt``, ``_asn``.

DQ bit meanings differ between ACS/WFC3-UVIS and WFC3-IR; the matching
dictionary is attached (see :mod:`astron.core.dq`). Units come from ``BUNIT``
(``ELECTRONS``, ``ELECTRONS/S``, ``COUNTS/S``) and are never converted.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from astron.adapters import fits_common as fc
from astron.adapters import reference
from astron.adapters.base import ObservatoryAdapter, register
from astron.adapters.generic_fits import build_image_observation
from astron.core.dq import hst_dictionary
from astron.core.errors import UnsupportedProductError
from astron.core.vocabulary import ImplementationStatus

REJECTED = {"raw": "raw, uncalibrated", "ima": "IR intermediate MultiAccum", "spt": "support file", "asn": "association table"}


def _suffix(path: Path) -> str:
    stem = path.name.split(".")[0]
    return stem.rsplit("_", 1)[-1].lower() if "_" in stem else ""


def _filter(primary) -> str | None:
    for key in ("FILTER", "FILTER1", "FILTER2"):
        value = fc.clean(primary.get(key))
        if value and not str(value).upper().startswith("CLEAR"):
            return str(value)
    return None


class HubbleAdapter(ObservatoryAdapter):
    name = "hubble"
    observatory = "Hubble Space Telescope"
    status = ImplementationStatus.FULLY_IMPLEMENTED
    supported_products = "ACS and WFC3 calibrated images (_flt, _flc per chip) and drizzled images (_drz, _drc)."
    limitations = (
        "One chip per Observation; mosaic both chips with drizzled products instead.",
        "Drizzled WHT maps are not converted to uncertainty.",
        "Distortion: _flt/_flc FITS WCS includes SIP where present; detector-to-image lookup tables (D2IMARR/WCSDVARR) are read by astropy when present.",
        "WFPC2, STIS, COS and NICMOS are not supported by this adapter.",
    )

    def identify(self, path: Path) -> float:
        header = fc.primary_header(path)
        if header is None:
            return 0.0
        return 0.95 if str(header.get("TELESCOP", "")).strip().upper() == "HST" else 0.0

    def open(self, path: Path, chip: int = 1, **options: Any):
        suffix = _suffix(path)
        if suffix in REJECTED:
            raise UnsupportedProductError(f"{path.name} is an HST '{suffix}' file ({REJECTED[suffix]}); not analysed.")
        with fc.open_fits(path) as (hdul, sha, nbytes):
            primary = hdul[0].header
            instrument = fc.first([primary], "INSTRUME")
            if str(instrument or "").upper() not in {"ACS", "WFC3"}:
                raise UnsupportedProductError(f"HST instrument {instrument!r} is not supported (ACS, WFC3 only).")
            detector = fc.first([primary], "DETECTOR")
            drizzled = suffix in {"drz", "drc"} or fc.find_hdu(hdul, "WHT") is not None and fc.find_hdu(hdul, "DQ") is None
            sci = fc.find_hdu(hdul, "SCI", None if drizzled else chip)
            if sci is None or sci.data is None or np.ndim(sci.data) != 2:
                raise UnsupportedProductError(f"{path.name} has no 2-D SCI extension (chip {chip}).")
            extras = {}
            if drizzled:
                err_hdu = dq_hdu = None
                for name in ("WHT", "CTX"):
                    hdu = fc.find_hdu(hdul, name)
                    if hdu is not None and hdu.data is not None and np.shape(hdu.data) == np.shape(sci.data):
                        extras[name.lower()] = np.array(hdu.data, copy=True)
            else:
                err_hdu = fc.find_hdu(hdul, "ERR", chip)
                dq_hdu = fc.find_hdu(hdul, "DQ", chip)
            obs = build_image_observation(
                path, sha256=sha, nbytes=nbytes, science_hdu=sci, adapter=self,
                observatory=self.observatory, primary=primary,
                err_hdu=err_hdu, err_type="STDDEV", dq_hdu=dq_hdu,
                dq_dictionary=hst_dictionary(instrument, detector),
                instrument=instrument, detector=detector, filter_name=_filter(primary),
                observation_id=fc.first([primary], "ROOTNAME", "ASN_ID"),
                product_level="drizzled" if drizzled else "calibrated",
                product_type=suffix.upper() or None,
                calibration={"cal_ver": fc.first([primary], "CAL_VER"),
                             "pipeline": fc.first([primary], "OPUS_VER")},
                psf_fwhm_arcsec=reference.hst_fwhm(instrument, detector),
                extra_planes=extras,
                metadata={"chip": None if drizzled else chip, "proposal_id": fc.first([primary], "PROPOSID"),
                          "drizzle_weight_note": "WHT is a drizzle weight, not an inverse variance." if drizzled else None},
            )
            obs.wcs_kind = "FITS" if obs.wcs is not None else "NONE"
            return obs


register(HubbleAdapter())
