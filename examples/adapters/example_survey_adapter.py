"""Minimal example adapter for a fictional 'Example Survey Telescope' (EST).

Used by docs/adding_an_observatory.md and exercised by tests. EST files are
FITS with an IMAGE extension (unit in BUNIT), a NOISE extension (1-sigma) and
a FLAGS extension, and TELESCOP = 'EST'.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from achird.adapters import fits_common as fc
from achird.adapters.base import ObservatoryAdapter, register
from achird.adapters.generic_fits import build_image_observation
from achird.core.errors import UnsupportedProductError
from achird.core.vocabulary import ImplementationStatus


class ExampleSurveyAdapter(ObservatoryAdapter):
    name = "example_survey"
    observatory = "Example Survey Telescope"
    status = ImplementationStatus.EXPERIMENTAL
    supported_products = "EST calibrated images (IMAGE + NOISE + FLAGS extensions)."
    limitations = ("Fictional instrument used to document the adapter interface.",
                   "FLAGS bits are opaque (no dictionary).")

    def identify(self, path: Path) -> float:
        # Must never raise: return 0 for anything unreadable.
        if not fc.is_fits(path):
            return 0.0
        try:
            with fc.open_fits(path) as (hdul, _sha, _n):
                return 0.9 if str(hdul[0].header.get("TELESCOP", "")).upper() == "EST" else 0.0
        except Exception:
            return 0.0

    def open(self, path: Path, **options: Any):
        with fc.open_fits(path) as (hdul, sha, nbytes):
            sci = fc.find_hdu(hdul, "IMAGE")
            if sci is None:
                raise UnsupportedProductError(f"{path.name}: no IMAGE extension; is this an EST calibrated image?")
            primary = hdul[0].header
            return build_image_observation(
                path, sha256=sha, nbytes=nbytes, science_hdu=sci, adapter=self,
                observatory=self.observatory, primary=primary,
                err_hdu=fc.find_hdu(hdul, "NOISE"), err_type="STDDEV",
                dq_hdu=fc.find_hdu(hdul, "FLAGS"), dq_dictionary=None,
                instrument=fc.first([primary], "INSTRUME"),
                filter_name=fc.first([primary], "FILTER"),
                observation_id=fc.first([primary], "OBS_ID"),
                product_type="CALIBRATED_IMAGE",
            )


register(ExampleSurveyAdapter())
