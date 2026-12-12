"""Vera C. Rubin Observatory / LSST adapter (LSST Science Pipelines Exposure FITS).

Rubin image products written by the LSST Science Pipelines (``calexp``,
``visit_image``, ``deepCoadd``, difference images) are multi-extension FITS
with ``IMAGE``, ``MASK`` and ``VARIANCE`` planes (HDUs 1–3). The mask header
declares its own bit planes with ``MP_<NAME>`` keywords; ASTRON builds the DQ
dictionary from those keywords instead of assuming one (see
:func:`astron.core.dq.rubin_mask_dictionary`).

Difference images are labelled ``product_type='DIFFERENCE_IMAGE'`` when the
filename contains ``diff`` (Butler dataset naming); detections on them are
changes relative to a template, not static sources.

Access: Rubin data are served through the Rubin Science Platform to data-rights
holders. ASTRON reads files you have downloaded; it does not access the RSP or
bypass its authentication. Alert-stream ingestion is not implemented; alert
light curves can be loaded as CSV through :mod:`astron.time_domain.io`.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from astron.adapters import fits_common as fc
from astron.adapters.base import ObservatoryAdapter, register
from astron.adapters.generic_fits import build_image_observation
from astron.core.dq import rubin_mask_dictionary
from astron.core.errors import UnsupportedProductError
from astron.core.vocabulary import ImplementationStatus


class RubinAdapter(ObservatoryAdapter):
    name = "rubin"
    observatory = "Vera C. Rubin Observatory"
    status = ImplementationStatus.PARTIALLY_IMPLEMENTED
    supported_products = "LSST Science Pipelines Exposure FITS (IMAGE/MASK/VARIANCE): calexp, visit_image, coadds, difference images."
    limitations = (
        "No Butler or RSP access; files must be downloaded by the user under Rubin data rights.",
        "Alert packets (Avro) are not parsed.",
        "PSF model stored in the Exposure (archive HDUs) is not read; measured image PSF is used instead.",
    )

    def identify(self, path: Path) -> float:
        if not fc.is_fits(path):
            return 0.0
        try:
            from astropy.io import fits

            with fits.open(path) as hdul:
                names = {str(h.header.get("EXTTYPE", h.header.get("EXTNAME", ""))).upper() for h in hdul[1:4]}
        except Exception:
            return 0.0
        return 0.9 if {"IMAGE", "MASK", "VARIANCE"} <= names else 0.0

    def open(self, path: Path, **options: Any):
        with fc.open_fits(path) as (hdul, sha, nbytes):
            by_type = {}
            for hdu in hdul[1:]:
                key = str(hdu.header.get("EXTTYPE", hdu.header.get("EXTNAME", ""))).upper()
                by_type.setdefault(key, hdu)
            image, mask, var = by_type.get("IMAGE"), by_type.get("MASK"), by_type.get("VARIANCE")
            if image is None:
                raise UnsupportedProductError(f"{path.name}: no IMAGE HDU.")
            primary = hdul[0].header
            dictionary = rubin_mask_dictionary(mask.header) if mask is not None else None
            diff = "diff" in path.name.lower()
            return build_image_observation(
                path, sha256=sha, nbytes=nbytes, science_hdu=image, adapter=self, observatory=self.observatory,
                primary=primary, err_hdu=var, err_type="VARIANCE", dq_hdu=mask, dq_dictionary=dictionary,
                instrument=fc.first([primary], "INSTRUME") or "LSSTCam",
                detector=fc.first([primary], "DETECTOR", "CCDNUM"),
                filter_name=fc.first([primary], "FILTER", "BAND"),
                observation_id=fc.first([primary], "EXPID", "VISIT", "OBSID"),
                product_level="processed",
                product_type="DIFFERENCE_IMAGE" if diff else "EXPOSURE",
                metadata={"mask_planes_source": "MP_* keywords" if dictionary else None},
            )


register(RubinAdapter())
