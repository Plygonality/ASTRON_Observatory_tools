"""ESO (VLT and other La Silla Paranal instruments) Phase 3 product adapter.

ESO Science Data Products declare their category in ``PRODCATG``:

* ``SCIENCE.SPECTRUM``: one binary-table row whose array columns hold
  wavelength (``WAVE``), flux (``FLUX``, or ``FLUX_REDUCED``) and error
  (``ERR``) → :class:`Spectrum1D`. Column units are copied.
* ``SCIENCE.IMAGE``: primary or first image extension → :class:`Observation`.
  Error/weight extensions are attached when they are named ``ERR``/``ERRS``.
* ``SCIENCE.CUBE`` (e.g. MUSE): ``DATA`` extension cube → :class:`SpectralCube`
  (``STAT`` variance cube noted, not loaded, to limit memory).

Other categories (``ANCILLARY.*``, ``SCIENCE.SRCTBL`` catalogues) are refused.
Raw ESO frames are not supported.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from achird.adapters import fits_common as fc
from achird.adapters.base import ObservatoryAdapter, classify_kind, read_acquisition_record, register
from achird.adapters.generic_fits import build_image_observation
from achird.core.errors import UnsupportedProductError
from achird.core.provenance import ProvenanceRecord
from achird.core.vocabulary import ImplementationStatus
from achird.models.spectrum import Spectrum1D


def read_sdp_spectrum(path: Path, adapter: ObservatoryAdapter, observatory: str, synthetic: bool = False) -> Spectrum1D:
    with fc.open_fits(path) as (hdul, sha, nbytes):
        primary = hdul[0].header
        table = None
        for hdu in hdul[1:]:
            if hasattr(hdu, "columns"):
                table = hdu
                break
        if table is None:
            raise UnsupportedProductError(f"{path.name}: no binary table with spectral columns.")
        names = {n.upper(): n for n in table.columns.names}
        wave_col = names.get("WAVE") or names.get("WAVELENGTH") or names.get("LAMBDA")
        flux_col = names.get("FLUX") or names.get("FLUX_REDUCED")
        if wave_col is None or flux_col is None:
            raise UnsupportedProductError(f"{path.name}: needs WAVE and FLUX columns; found {sorted(names)}.")
        err_col = names.get("ERR") or names.get("ERR_REDUCED") or names.get("FLUX_ERR")
        row = table.data[0]
        acquisition = read_acquisition_record(path, sha)
        kind, note = classify_kind(acquisition, synthetic=synthetic, observatory=observatory)
        return Spectrum1D(
            spectral_axis=np.ravel(np.array(row[wave_col], dtype=float)),
            flux=np.ravel(np.array(row[flux_col], dtype=float)),
            flux_err=None if err_col is None else np.ravel(np.array(row[err_col], dtype=float)),
            observatory=observatory, data_kind=kind,
            provenance=ProvenanceRecord(str(path.resolve()), path.name, sha, nbytes, adapter.name, adapter.version,
                                        archive=(acquisition or {}).get("archive"),
                                        archive_id=(acquisition or {}).get("archive_id"), reader="astropy.io.fits",
                                        notes=[note]),
            spectral_unit=table.columns[wave_col].unit, spectral_type="WAVELENGTH",
            flux_unit=table.columns[flux_col].unit,
            instrument=fc.first([primary], "INSTRUME"), target=fc.first([primary], "OBJECT"),
            ra_deg=fc.as_float(primary.get("RA")), dec_deg=fc.as_float(primary.get("DEC")),
            metadata={"prodcatg": fc.first([primary], "PRODCATG"), "primary_header": fc.header_subset(primary)},
        )


class ESOAdapter(ObservatoryAdapter):
    name = "eso"
    observatory = "European Southern Observatory"
    status = ImplementationStatus.PARTIALLY_IMPLEMENTED
    supported_products = "ESO Phase 3 science products: SCIENCE.SPECTRUM, SCIENCE.IMAGE, SCIENCE.CUBE."
    limitations = (
        "No instrument-specific DQ dictionaries; ESO image products rarely carry DQ planes.",
        "MUSE STAT variance cubes are not loaded (memory).",
        "Raw frames and catalogue products are refused.",
    )

    def identify(self, path: Path) -> float:
        header = fc.primary_header(path)
        if header is None:
            return 0.0
        origin = str(header.get("ORIGIN", "")).upper()
        telescope = str(header.get("TELESCOP", "")).upper()
        if "PRODCATG" in header and ("ESO" in origin or telescope.startswith(("ESO", "VLT", "UT"))):
            return 0.9
        return 0.0

    def open(self, path: Path, **options: Any):
        header = fc.primary_header(path)
        category = str(header.get("PRODCATG", "")).upper()
        observatory = f"ESO {fc.clean(header.get('TELESCOP')) or ''}".strip()
        if category == "SCIENCE.SPECTRUM":
            return read_sdp_spectrum(path, self, observatory)
        if category == "SCIENCE.CUBE":
            from achird.adapters.alma import cube_from_hdu

            with fc.open_fits(path) as (hdul, sha, nbytes):
                data = fc.find_hdu(hdul, "DATA") or fc.first_image_hdu(hdul, 3)
                if data is None:
                    raise UnsupportedProductError(f"{path.name}: no cube data.")
                return cube_from_hdu(path, data, hdul[0].header, sha, nbytes, self, observatory)
        if category == "SCIENCE.IMAGE":
            with fc.open_fits(path) as (hdul, sha, nbytes):
                sci = fc.first_image_hdu(hdul, 2)
                if sci is None:
                    raise UnsupportedProductError(f"{path.name}: no 2-D image.")
                err = fc.find_hdu(hdul, "ERR") or fc.find_hdu(hdul, "ERRS")
                primary = hdul[0].header
                return build_image_observation(
                    path, sha256=sha, nbytes=nbytes, science_hdu=sci, adapter=self, observatory=observatory,
                    primary=primary, err_hdu=err, err_type="STDDEV",
                    instrument=fc.first([primary], "INSTRUME"),
                    filter_name=fc.first([primary], "FILTER", "HIERARCH ESO INS FILT1 NAME"),
                    observation_id=fc.first([primary], "ARCFILE", "PROV1"), product_level="Phase 3",
                    product_type=category,
                )
        raise UnsupportedProductError(f"{path.name}: ESO product category {category!r} is not supported.")


register(ESOAdapter())
