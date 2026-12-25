"""Synthetic data adapter.

Reads ACHIRD's declared synthetic FITS (``ASTRKIND = 'SYNTHETIC'``) of every
kind (image, light curve, spectrum, cube), and the legacy NPZ scenes of the
three predecessor projects so their test data remain usable:

* NGRST-Discovery-Toolkit scenes (array ``data``, optional ``dq``/``err``),
* RomanRecover scenes (array ``image``, optional ``mask``),
* RomanArtifactLens declared NPZ (``science`` plus ``declaration``).

All of them are :attr:`DataKind.SYNTHETIC`. None is given a Roman data level.
This resolves audit finding C-02 by reading the three layouts explicitly
without relabelling any of them as observations.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from achird.adapters import fits_common as fc
from achird.adapters.base import ObservatoryAdapter, register
from achird.adapters.generic_fits import build_image_observation
from achird.core.errors import InvalidDataError
from achird.core.provenance import ProvenanceRecord, sha256_file
from achird.core.vocabulary import DataKind, ImplementationStatus
from achird.models.observation import Observation, SourcedValue, validate_observation
from achird.synthetic import synthetic_dq_dictionary


class SyntheticAdapter(ObservatoryAdapter):
    name = "synthetic"
    observatory = "Synthetic (ACHIRD test data)"
    status = ImplementationStatus.FULLY_IMPLEMENTED
    supported_products = "ACHIRD synthetic FITS (images, light curves, spectra, cubes) and legacy NGRST/Recover/ArtifactLens NPZ scenes."
    limitations = ("Synthetic data test software behaviour only; results are never observations.",)

    def identify(self, path: Path) -> float:
        if path.suffix.lower() == ".npz":
            return 0.9
        header = fc.primary_header(path)
        if header is not None and str(header.get("ASTRKIND", "")).upper() == "SYNTHETIC":
            return 1.0
        return 0.0

    def open(self, path: Path, **options: Any):
        if path.suffix.lower() == ".npz":
            return self._npz(path)
        header = fc.primary_header(path)
        observatory = str(header.get("TELESCOP", "SYNTHETIC"))
        with fc.open_fits(path) as (hdul, sha, nbytes):
            if fc.find_hdu(hdul, "LIGHTCURVE") is not None:
                kind = "lightcurve"
            elif str(header.get("PRODCATG", "")).upper() == "SCIENCE.SPECTRUM":
                kind = "spectrum"
            elif hdul[0].data is not None and np.ndim(hdul[0].data) >= 3:
                kind = "cube"
            else:
                kind = "image"
                sci = fc.find_hdu(hdul, "SCI") or fc.first_image_hdu(hdul, 2)
                psf = fc.as_float(sci.header.get("PSF_FWHM"))
                return build_image_observation(
                    path, sha256=sha, nbytes=nbytes, science_hdu=sci, adapter=self, observatory=observatory,
                    primary=hdul[0].header, err_hdu=fc.find_hdu(hdul, "ERR"), err_type="STDDEV",
                    dq_hdu=fc.find_hdu(hdul, "DQ"), dq_dictionary=synthetic_dq_dictionary(), synthetic=True,
                    instrument=fc.first([hdul[0].header], "INSTRUME"),
                    filter_name=fc.first([hdul[0].header], "FILTER"),
                    observation_id=fc.first([hdul[0].header], "OBS_ID"),
                    product_level="SYNTHETIC", product_type="SYNTHETIC_IMAGE",
                    psf_fwhm_arcsec=SourcedValue(psf, "synthetic generator header PSF_FWHM") if psf else SourcedValue(None),
                )
        if kind == "lightcurve":
            from achird.adapters.tess import read_lightcurve_fits
            from achird.core.dq import tess_quality_dictionary

            return read_lightcurve_fits(path, self, observatory, options.get("flux_column"), synthetic=True,
                                        quality_dictionary=tess_quality_dictionary())
        if kind == "spectrum":
            from achird.adapters.eso import read_sdp_spectrum

            return read_sdp_spectrum(path, self, observatory, synthetic=True)
        from achird.adapters.alma import open_radio_fits

        return open_radio_fits(path, self, observatory, synthetic=True)

    def _npz(self, path: Path) -> Observation:
        sha, nbytes = sha256_file(path)
        with np.load(path, allow_pickle=False) as npz:
            keys = set(npz.files)
            if "data" in keys:
                layout, science = "NGRST-Discovery-Toolkit", npz["data"]
                dq = npz["dq"] if "dq" in keys else None
                err = npz["err"] if "err" in keys else None
            elif "image" in keys:
                layout, science = "RomanRecover", npz["image"]
                dq = None
                err = None
            elif "science" in keys and "declaration" in keys:
                layout, science = "RomanArtifactLens", npz["science"]
                dq = npz["dq"] if "dq" in keys else None
                err = npz["err"] if "err" in keys else None
            else:
                raise InvalidDataError(
                    f"{path.name}: NPZ has none of the recognised arrays (data, image, science+declaration)."
                )
            science = np.array(science, dtype=np.float64, copy=True)
            dq = None if dq is None else np.array(dq, copy=True)
            err = None if err is None else np.array(err, dtype=np.float64, copy=True)
        if dq is not None and (dq.dtype.kind not in "ui" or (dq.dtype.kind == "i" and np.any(dq < 0))):
            dq = None
        obs = Observation(
            science=science, observatory="Synthetic (legacy NPZ)", data_kind=DataKind.SYNTHETIC,
            data_kind_note=f"Legacy {layout} synthetic NPZ scene. Not a telescope observation.",
            provenance=ProvenanceRecord(str(path.resolve()), path.name, sha, nbytes, self.name, self.version,
                                        reader="numpy.load", notes=[f"layout={layout}"]),
            uncertainty=err, uncertainty_type="STDDEV" if err is not None else None,
            dq=None if dq is None else dq.astype(np.uint32), dq_dictionary=None,
            unit=None, unit_note="Legacy synthetic scene in dimensionless generator units.",
            product_level="SYNTHETIC", product_type=f"LEGACY_NPZ_{layout}",
        )
        obs.issues = validate_observation(obs)
        return obs


register(SyntheticAdapter())
