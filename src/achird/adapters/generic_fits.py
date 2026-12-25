"""Generic FITS image adapter, plus the image builder other FITS adapters reuse.

Reads the first 2-D image HDU (or ``ext=``), and optional uncertainty and DQ
extensions named ``ERR``/``ERROR``/``SIGMA``/``RMS`` (standard deviation),
``VAR``/``VARIANCE`` (variance), ``IVAR``/``IVM`` (inverse variance) and
``DQ``/``MASK``/``FLAGS``. The DQ plane has no flag dictionary, so its bits are
treated as opaque (any nonzero value excludes the pixel by default).
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits

from achird.adapters import fits_common as fc
from achird.adapters.base import ObservatoryAdapter, classify_kind, read_acquisition_record, register
from achird.core.dq import DQDictionary
from achird.core.errors import InvalidDataError, UnsupportedProductError
from achird.core.provenance import ProvenanceRecord
from achird.core.vocabulary import DataKind, ImplementationStatus
from achird.models.observation import MISSING, Observation, SourcedValue, validate_observation

ERR_NAMES = {"ERR": "STDDEV", "ERROR": "STDDEV", "SIGMA": "STDDEV", "RMS": "STDDEV", "STD": "STDDEV",
             "VAR": "VARIANCE", "VARIANCE": "VARIANCE", "IVAR": "INVERSE_VARIANCE", "IVM": "INVERSE_VARIANCE"}
DQ_NAMES = ("DQ", "MASK", "FLAGS", "FLAG", "BPM")


def build_image_observation(
    path: Path,
    *,
    sha256: str,
    nbytes: int,
    science_hdu: Any,
    adapter: ObservatoryAdapter,
    observatory: str,
    primary: fits.Header | None,
    err_hdu: Any = None,
    err_type: str | None = None,
    dq_hdu: Any = None,
    dq_dictionary: DQDictionary | None = None,
    simulated: bool = False,
    synthetic: bool = False,
    unit_note_if_missing: str | None = None,
    extra_planes: dict[str, np.ndarray] | None = None,
    **fields: Any,
) -> Observation:
    """Assemble an :class:`Observation` from already-located HDUs."""
    sci_header = science_hdu.header
    headers = [sci_header, primary]
    science = fc.float_copy(science_hdu.data)
    if science.ndim != 2:
        raise UnsupportedProductError(f"Science HDU has shape {science.shape}, not a 2-D image.")
    uncertainty = None
    if err_hdu is not None and err_hdu.data is not None:
        uncertainty = fc.float_copy(err_hdu.data)
        if uncertainty.shape != science.shape:
            raise InvalidDataError(f"Uncertainty shape {uncertainty.shape} != science {science.shape}.")
    else:
        err_type = None
    dq = None
    if dq_hdu is not None and dq_hdu.data is not None:
        try:
            dq = fc.int_copy(dq_hdu.data)
        except ValueError:
            dq = None
            dq_dictionary = None
        if dq is not None and dq.shape != science.shape:
            raise InvalidDataError(f"DQ shape {dq.shape} != science {science.shape}.")
    if dq is None:
        dq_dictionary = None

    wcs, wcs_kind = fc.celestial_wcs(sci_header)
    unit = fc.first([sci_header, primary], "BUNIT")
    acquisition = read_acquisition_record(path, sha256)
    kind, kind_note = classify_kind(acquisition, simulated=simulated, synthetic=synthetic, observatory=observatory)
    provenance = ProvenanceRecord(
        path=str(path.resolve()),
        filename=path.name,
        sha256=sha256,
        nbytes=nbytes,
        adapter=adapter.name,
        adapter_version=adapter.version,
        source_url=(acquisition or {}).get("source_url"),
        archive=(acquisition or {}).get("archive"),
        archive_id=(acquisition or {}).get("archive_id"),
        reader="astropy.io.fits",
    )
    scale = fields.pop("pixel_scale_arcsec", None) or fc.pixel_scale_from_wcs(wcs, science.shape)
    obs = Observation(
        science=science,
        observatory=observatory,
        data_kind=kind,
        data_kind_note=kind_note,
        provenance=provenance,
        uncertainty=uncertainty,
        uncertainty_type=err_type if uncertainty is not None else None,
        dq=dq,
        dq_dictionary=dq_dictionary,
        wcs=wcs,
        wcs_kind=wcs_kind,
        unit=str(unit) if unit is not None else None,
        unit_note=None if unit is not None else (unit_note_if_missing or "No BUNIT keyword; no unit assumed."),
        observation_date=fields.pop("observation_date", None) or fc.observation_date(headers),
        exposure_time_s=fields.pop("exposure_time_s", None)
        or fc.as_float(fc.first(headers, "EXPTIME", "EFFEXPTM", "XPOSURE", "EXPOSURE")),
        pixel_scale_arcsec=scale,
        metadata={"primary_header": fc.header_subset(primary), "science_header": fc.header_subset(sci_header),
                  **fields.pop("metadata", {})},
        extra_planes=extra_planes or {},
        **fields,
    )
    obs.issues = validate_observation(obs)
    return obs


class GenericFITSAdapter(ObservatoryAdapter):
    name = "generic_fits"
    observatory = "Generic FITS"
    status = ImplementationStatus.FULLY_IMPLEMENTED
    supported_products = "Any FITS file with a 2-D image HDU and an optional celestial WCS."
    limitations = (
        "No instrument knowledge: DQ bits are opaque, no PSF reference value.",
        "Observatory name copied from TELESCOP when present; otherwise 'UNKNOWN'.",
    )

    def identify(self, path: Path) -> float:
        return 0.1 if fc.is_fits(path) else 0.0

    def open(self, path: Path, ext: int | str | None = None, **options: Any) -> Observation:
        with fc.open_fits(path) as (hdul, sha, nbytes):
            primary = hdul[0].header
            if ext is not None:
                sci = hdul[ext]
            else:
                sci = fc.find_hdu(hdul, "SCI") or fc.first_image_hdu(hdul, 2)
            if sci is None or sci.data is None or np.ndim(sci.data) != 2:
                raise UnsupportedProductError(f"{path.name} has no 2-D image HDU.")
            err_hdu, err_type = None, None
            for name, kind in ERR_NAMES.items():
                hdu = fc.find_hdu(hdul, name)
                if hdu is not None and hdu.data is not None and np.shape(hdu.data) == np.shape(sci.data):
                    err_hdu, err_type = hdu, kind
                    break
            dq_hdu = None
            for name in DQ_NAMES:
                hdu = fc.find_hdu(hdul, name)
                if hdu is not None and hdu.data is not None and np.shape(hdu.data) == np.shape(sci.data):
                    dq_hdu = hdu
                    break
            telescope = fc.first([primary, sci.header], "TELESCOP") or "UNKNOWN"
            synthetic = str(primary.get("ASTRKIND", "")).upper() == "SYNTHETIC"
            return build_image_observation(
                path, sha256=sha, nbytes=nbytes, science_hdu=sci, adapter=self,
                observatory=str(telescope), primary=primary, err_hdu=err_hdu, err_type=err_type,
                dq_hdu=dq_hdu, dq_dictionary=None, synthetic=synthetic,
                instrument=fc.first([primary, sci.header], "INSTRUME"),
                detector=fc.first([primary, sci.header], "DETECTOR"),
                filter_name=fc.first([primary, sci.header], "FILTER", "FILTER1", "BAND"),
                observation_id=fc.first([primary, sci.header], "OBS_ID", "OBSID", "ROOTNAME"),
                product_type="IMAGE",
            )


register(GenericFITSAdapter())


def sourced(value: float | None, source: str) -> SourcedValue:
    return SourcedValue(value, source) if value is not None else MISSING


__all__ = ["GenericFITSAdapter", "build_image_observation", "DataKind"]
