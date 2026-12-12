"""James Webb Space Telescope adapter (calibrated FITS products from MAST).

Supported:

* Stage 2 calibrated images ``*_cal.fits`` / ``*_crf.fits`` (SCI, ERR, DQ,
  VAR_POISSON, VAR_RNOISE, VAR_FLAT). Product level ``2b``.
* Stage 3 resampled mosaics ``*_i2d.fits`` (SCI, ERR, CON, WHT, VAR_*;
  **no DQ plane** — that absence is recorded, not filled). Level ``3``.
* 1-D extracted spectra ``*_x1d.fits`` → :class:`Spectrum1D` (EXTRACT1D table).
* IFU cubes ``*_s3d.fits`` → :class:`SpectralCube`.

Rejected: ``_uncal``, ``_ramp``, ``_rate``, ``_rateints``, ``_calints`` and any
image whose ``S_PHOTOM`` step status is present and not ``COMPLETE``. Those are
not flux-calibrated science images and ASTRON does not claim to analyse them.

WCS: the SCI header carries a FITS approximation of the pipeline GWCS. It is
used and labelled ``FITS_APPROXIMATION``. For sub-pixel astrometry, use the
GWCS stored in the ASDF extension with the ``jwst`` package.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from astron.adapters import fits_common as fc
from astron.adapters import reference
from astron.adapters.base import ObservatoryAdapter, classify_kind, read_acquisition_record, register
from astron.adapters.generic_fits import build_image_observation
from astron.core.dq import jwst_dictionary
from astron.core.errors import UnsupportedProductError
from astron.core.provenance import ProvenanceRecord
from astron.core.vocabulary import ImplementationStatus
from astron.models.observation import SourcedValue
from astron.models.spectrum import Spectrum1D

REJECTED_SUFFIXES = {
    "uncal": "raw ramps (stage 0)",
    "ramp": "corrected ramps (stage 1 intermediate)",
    "rate": "count-rate slope image without flat-field or flux calibration (stage 1)",
    "rateints": "per-integration slope images (stage 1)",
    "calints": "per-integration calibrated cube (time-series product)",
    "trapsfilled": "trap-state intermediate",
}


def _suffix(path: Path) -> str:
    stem = path.name.split(".")[0]
    return stem.rsplit("_", 1)[-1].lower() if "_" in stem else ""


class JWSTAdapter(ObservatoryAdapter):
    name = "jwst"
    observatory = "James Webb Space Telescope"
    status = ImplementationStatus.FULLY_IMPLEMENTED
    supported_products = "Calibrated images (_cal, _crf, _i2d), 1-D spectra (_x1d), IFU cubes (_s3d) as FITS."
    limitations = (
        "Uses the FITS WCS approximation in the SCI header, not the full GWCS.",
        "Reference PSF FWHM table covers NIRCam and MIRI imaging filters only.",
        "Slit spectra with multiple EXTRACT1D extensions: the first is read unless ext= is given.",
        "Tested with files constructed to the documented layout; not yet against MAST downloads in CI.",
    )

    def identify(self, path: Path) -> float:
        header = fc.primary_header(path)
        if header is None:
            return 0.0
        return 0.95 if str(header.get("TELESCOP", "")).strip().upper() == "JWST" else 0.0

    def open(self, path: Path, ext: int | str | None = None, **options: Any):
        suffix = _suffix(path)
        if suffix in REJECTED_SUFFIXES:
            raise UnsupportedProductError(
                f"{path.name} is a JWST '{suffix}' product ({REJECTED_SUFFIXES[suffix]}). ASTRON "
                "analyses calibrated _cal/_crf/_i2d images, _x1d spectra and _s3d cubes."
            )
        with fc.open_fits(path) as (hdul, sha, nbytes):
            primary = hdul[0].header
            if suffix == "x1d" or fc.find_hdu(hdul, "EXTRACT1D") is not None:
                return self._spectrum(path, hdul, sha, nbytes, ext)
            sci = fc.find_hdu(hdul, "SCI")
            if sci is None or sci.data is None:
                raise UnsupportedProductError(f"{path.name} has no SCI extension.")
            if np.ndim(sci.data) == 3 and suffix == "s3d":
                from astron.adapters.alma import cube_from_hdu

                return cube_from_hdu(path, sci, primary, sha, nbytes, self, "JWST", err_hdu=fc.find_hdu(hdul, "ERR"))
            if np.ndim(sci.data) != 2:
                raise UnsupportedProductError(f"{path.name} SCI has shape {np.shape(sci.data)}; ASTRON image analysis needs 2-D.")
            photom = str(primary.get("S_PHOTOM", "")).strip().upper()
            if photom and photom != "COMPLETE":
                raise UnsupportedProductError(
                    f"{path.name}: S_PHOTOM = {photom!r}. The image is not flux calibrated."
                )
            instrument = fc.first([primary], "INSTRUME")
            filter_name = fc.first([primary], "FILTER")
            pupil = fc.first([primary], "PUPIL")
            if pupil and str(pupil).upper() not in {"CLEAR", "CLEARP"} and str(pupil).upper().startswith("F"):
                filter_name = f"{filter_name}+{pupil}"  # NIRCam pupil-wheel filters
            pixar = fc.as_float(sci.header.get("PIXAR_A2"))
            scale = SourcedValue(float(np.sqrt(pixar)), "SCI header PIXAR_A2 (nominal pixel area)") if pixar else None
            level = "3" if suffix == "i2d" else "2b"
            extras = {}
            for name in ("VAR_POISSON", "VAR_RNOISE", "VAR_FLAT", "WHT", "CON"):
                hdu = fc.find_hdu(hdul, name)
                if hdu is not None and hdu.data is not None and np.shape(hdu.data) == np.shape(sci.data):
                    extras[name.lower()] = fc.float_copy(hdu.data)
            dq_hdu = fc.find_hdu(hdul, "DQ")
            obs = build_image_observation(
                path, sha256=sha, nbytes=nbytes, science_hdu=sci, adapter=self,
                observatory=self.observatory, primary=primary,
                err_hdu=fc.find_hdu(hdul, "ERR"), err_type="STDDEV",
                dq_hdu=dq_hdu, dq_dictionary=jwst_dictionary(),
                instrument=instrument, detector=fc.first([primary], "DETECTOR"),
                filter_name=filter_name,
                observation_id=fc.first([primary], "OBS_ID", "FILENAME"),
                product_level=level,
                product_type=fc.first([primary], "DATAMODL") or suffix.upper(),
                calibration={"cal_ver": fc.first([primary], "CAL_VER"),
                             "crds_context": fc.first([primary], "CRDS_CTX")},
                psf_fwhm_arcsec=reference.jwst_fwhm(instrument, str(filter_name).split("+")[-1] if filter_name else None),
                extra_planes=extras,
                metadata={"program": fc.first([primary], "PROGRAM"), "exp_type": fc.first([primary], "EXP_TYPE")},
                **({"pixel_scale_arcsec": scale} if scale else {}),
            )
            obs.wcs_kind = "FITS_APPROXIMATION" if obs.wcs is not None else "NONE"
            return obs

    def _spectrum(self, path, hdul, sha, nbytes, ext) -> Spectrum1D:
        hdu = hdul[ext] if ext is not None else fc.find_hdu(hdul, "EXTRACT1D")
        data = hdu.data
        names = [n.upper() for n in data.columns.names]
        def col(name):
            return np.array(data[data.columns.names[names.index(name)]], dtype=float) if name in names else None
        wave, flux = col("WAVELENGTH"), col("FLUX")
        if wave is None or flux is None:
            raise UnsupportedProductError(f"{path.name} EXTRACT1D lacks WAVELENGTH/FLUX columns.")
        err = col("FLUX_ERROR")
        dq = col("DQ")
        unit = lambda name: data.columns[data.columns.names[names.index(name)]].unit if name in names else None  # noqa: E731
        primary = hdul[0].header
        acquisition = read_acquisition_record(path, sha)
        kind, note = classify_kind(acquisition, observatory="JWST")
        return Spectrum1D(
            spectral_axis=wave, flux=flux, flux_err=err,
            mask=None if dq is None else (dq.astype(np.int64) & 1) != 0,
            observatory=self.observatory, data_kind=kind,
            provenance=ProvenanceRecord(str(path.resolve()), path.name, sha, nbytes, self.name, self.version,
                                        archive=(acquisition or {}).get("archive"),
                                        archive_id=(acquisition or {}).get("archive_id"), reader="astropy.io.fits",
                                        notes=[note]),
            spectral_unit=unit("WAVELENGTH") or None, spectral_type="WAVELENGTH",
            flux_unit=unit("FLUX") or None,
            instrument=fc.first([primary], "INSTRUME"), target=fc.first([primary], "TARGPROP", "TARGNAME"),
            ra_deg=fc.as_float(primary.get("TARG_RA")), dec_deg=fc.as_float(primary.get("TARG_DEC")),
            metadata={"primary_header": fc.header_subset(primary)},
        )


register(JWSTAdapter())
