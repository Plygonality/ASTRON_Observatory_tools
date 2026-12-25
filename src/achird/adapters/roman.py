"""Nancy Grace Roman Space Telescope WFI adapter (ASDF via ``roman_datamodels``).

Ported from NGRST-Discovery-Toolkit 0.2.1 ``ngrst/io.py`` (Plygonality,
MIT licence), with its rules kept:

* ASDF is opened **only** through ``roman_datamodels.open``. Any failure is an
  error; the file is never re-read as a generic ASDF tree (audit A-03).
* ``ImageModel`` is L2 (calibrated rate image), ``MosaicModel`` is L3.
  Ramps (L1), guide windows and reference models are rejected: ACHIRD does not
  claim to analyse raw Roman products.
* A missing DQ plane stays missing (A-04). L3 mosaics normally have none.
* The STScI SOC / Roman Research Nexus origin is labelled ``SIMULATION`` only
  when it is backed by a calibration version or observation id; a schema
  placeholder origin is not enough. Nothing becomes ``OBSERVATION`` without an
  ACHIRD acquisition record.
* The file hash is checked before opening and after closing.

Changes from NGRST: arrays are kept in their native float32 precision to halve
memory (audit A-14), uncertainty is the ``err`` plane typed as ``STDDEV``,
variance planes are kept as extra planes, and the reference PSF FWHM for the
filter is attached with its source.
"""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any

import numpy as np

from achird.adapters import reference
from achird.adapters.base import ObservatoryAdapter, classify_kind, read_acquisition_record, register
from achird.adapters.fits_common import pixel_scale_from_wcs
from achird.core.dq import roman_dictionary
from achird.core.errors import InvalidDataError, OptionalDependencyError, UnsupportedProductError
from achird.core.provenance import ProvenanceRecord, package_version, sha256_file, verify_unchanged
from achird.core.vocabulary import DataKind, ImplementationStatus
from achird.models.observation import MISSING, Observation, SourcedValue, validate_observation

_UNIT_NOTES = {
    "L2": "No unit attached to the science array. The Roman WFI data-levels handbook describes L2 science units as DN/s; ACHIRD does not assume it.",
    "L3": "No unit attached to the science array. The Roman WFI data-levels handbook describes L3 science units as MJy/sr; ACHIRD does not assume it.",
}

_PLACEHOLDER = {"", "?", "None", "nan", "NaN"}


def _clean(value: object) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    if text in _PLACEHOLDER or text.startswith("-999999"):
        return None
    return text


def _get(obj: object, *names: str) -> Any:
    for name in names:
        if obj is None:
            return None
        try:
            obj = getattr(obj, name)
        except (AttributeError, KeyError):
            return None
    return obj


def _time_text(value: object) -> str | None:
    if value is None:
        return None
    isot = getattr(value, "isot", None)
    text = _clean(isot if isot is not None else value)
    if text and "T" in text and not text.endswith(("Z", "z")) and "+" not in text[10:] and "-" not in text[10:]:
        text += "Z"  # Roman exposure times are UTC
    return text


def _plane(model: object, name: str, shape: tuple[int, ...]) -> np.ndarray | None:
    value = _get(model, name)
    if value is None:
        return None
    array = np.array(np.asarray(value), copy=True)
    if array.shape != shape:
        raise InvalidDataError(f"{name} shape {array.shape} does not match data shape {shape}.")
    if array.dtype.kind == "f" and array.dtype.itemsize < 4:
        array = array.astype(np.float32)
    return array


def _dq(model: object, shape: tuple[int, ...]) -> np.ndarray | None:
    value = _get(model, "dq")
    if value is None:
        return None
    array = np.asarray(value)
    if array.shape != shape:
        raise InvalidDataError(f"DQ shape {array.shape} does not match data shape {shape}.")
    if array.dtype.kind not in "ui" or (array.dtype.kind == "i" and np.any(array < 0)):
        return None
    return np.array(array, dtype=np.uint32, copy=True)


def classify_roman(meta: object) -> tuple[bool, str]:
    """Return (is_simulation, reason). Ported from NGRST ``_classify_roman``."""
    origin = (_clean(_get(meta, "origin")) or "").upper()
    calibration = _clean(_get(meta, "calibration_software_version"))
    observation_id = _clean(_get(meta, "observation", "observation_id"))
    soc = "STSCI/SOC" in origin or "ROMAN RESEARCH NEXUS" in origin
    if soc and (calibration is not None or observation_id is not None):
        return True, "Provenance origin identifies an STScI SOC or Roman Research Nexus simulation."
    return False, ""


class RomanAdapter(ObservatoryAdapter):
    name = "roman"
    observatory = "Nancy Grace Roman Space Telescope"
    status = ImplementationStatus.FULLY_IMPLEMENTED
    supported_products = "WFI L2 ImageModel (_cal.asdf) and L3 MosaicModel (_coadd.asdf) via roman_datamodels."
    limitations = (
        "L1 ramps, guide windows and reference files are rejected (not analysed).",
        "L3 context-map joins back to L2 DQ are not implemented.",
        "Reference PSF FWHM per filter is approximate; measured image PSF is preferred.",
        "Tested against roman_datamodels create_fake_data products; not yet against archived flight data in CI.",
    )
    requires_extra = "roman"

    def identify(self, path: Path) -> float:
        if path.suffix.lower() != ".asdf":
            return 0.0
        try:
            with path.open("rb") as handle:
                head = handle.read(4096)
        except OSError:
            return 0.0
        if b"roman" in head.lower() or b"rdm" in head.lower():
            return 0.95
        return 0.5

    def open(self, path: Path, **options: Any) -> Observation:
        try:
            import roman_datamodels as rdm
            from roman_datamodels.datamodels import ImageModel, MosaicModel
        except ImportError as exc:
            raise OptionalDependencyError("roman_datamodels", "roman", "reading Roman ASDF files") from exc
        sha, nbytes = sha256_file(path)
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                model = rdm.open(path)
        except Exception as exc:
            raise UnsupportedProductError(
                f"roman_datamodels.open failed for {path.name}: {exc}. The file was not read "
                "as a generic ASDF science array."
            ) from exc
        try:
            if isinstance(model, ImageModel):
                level = "L2"
            elif isinstance(model, MosaicModel):
                level = "L3"
            else:
                raise UnsupportedProductError(
                    f"{type(model).__name__} is not a supported Roman science product. ACHIRD "
                    "accepts ImageModel (L2) and MosaicModel (L3); ramps and raw products are not analysed."
                )
            obs = self._from_model(model, level, path, sha, nbytes, caught)
        finally:
            close = getattr(model, "close", None)
            if callable(close):
                close()
            verify_unchanged(path, sha, nbytes)
        return obs

    def _from_model(self, model, level, path, sha, nbytes, caught) -> Observation:
        raw = _get(model, "data")
        if raw is None or np.ndim(raw) != 2:
            raise UnsupportedProductError(f"{type(model).__name__} has no 2-D science array.")
        unit_obj = getattr(raw, "unit", None)
        science = np.array(np.asarray(raw), copy=True)
        if science.dtype.kind != "f":
            science = science.astype(np.float32)
        shape = science.shape
        err = _plane(model, "err", shape)
        dq = _dq(model, shape)
        extras = {}
        for name in ("var_poisson", "var_rnoise", "var_flat", "weight", "var_sky"):
            plane = _plane(model, name, shape)
            if plane is not None:
                extras[name] = plane
        meta = _get(model, "meta")
        filter_name = _clean(_get(meta, "instrument", "optical_element")) or _clean(_get(meta, "instrument", "filter"))
        detector = _clean(_get(meta, "instrument", "detector"))
        wcs = _get(meta, "wcs")
        simulated, sim_note = classify_roman(meta)
        acquisition = read_acquisition_record(path, sha)
        kind, note = classify_kind(acquisition, simulated=simulated, observatory="Roman")
        if sim_note:
            note = f"{sim_note} {note}"
        filename_warning = " ".join(str(w.message) for w in caught if "Filename" in type(w.message).__name__) or None
        provenance = ProvenanceRecord(
            path=str(path.resolve()), filename=path.name, sha256=sha, nbytes=nbytes,
            adapter=self.name, adapter_version=self.version,
            source_url=(acquisition or {}).get("source_url"), archive=(acquisition or {}).get("archive"),
            archive_id=(acquisition or {}).get("archive_id"),
            reader=f"roman_datamodels {package_version('roman_datamodels')}",
            notes=[filename_warning] if filename_warning else [],
        )
        scale = pixel_scale_from_wcs(wcs, shape) if wcs is not None else MISSING
        if not scale.known:
            scale = SourcedValue(reference.ROMAN_WFI_PIXEL_ARCSEC, "Roman WFI nominal pixel scale (reference)")
        exposure_time = _get(meta, "exposure", "effective_exposure_time") or _get(meta, "exposure", "exposure_time")
        try:
            exposure_time = float(exposure_time) if exposure_time is not None else None
        except (TypeError, ValueError):
            exposure_time = None
        unit = _clean(unit_obj) if unit_obj is not None else None
        obs = Observation(
            science=science,
            observatory=self.observatory,
            data_kind=kind,
            data_kind_note=note,
            provenance=provenance,
            uncertainty=err,
            uncertainty_type="STDDEV" if err is not None else None,
            dq=dq,
            dq_dictionary=roman_dictionary() if dq is not None else None,
            wcs=wcs,
            wcs_kind="GWCS" if wcs is not None else "NONE",
            unit=unit,
            unit_note=None if unit else _UNIT_NOTES[level],
            instrument="WFI",
            detector=detector,
            filter_name=filter_name,
            observation_id=_clean(_get(meta, "observation", "observation_id")),
            observation_date=_time_text(_get(meta, "exposure", "start_time")),
            exposure_time_s=exposure_time,
            product_level=level,
            product_type=type(model).__name__,
            calibration={
                "software_name": _clean(_get(meta, "calibration_software_name")),
                "software_version": _clean(_get(meta, "calibration_software_version")),
                "origin": _clean(_get(meta, "origin")),
            },
            pixel_scale_arcsec=scale,
            psf_fwhm_arcsec=reference.roman_fwhm(filter_name),
            extra_planes=extras,
            metadata={"exposure_type": _clean(_get(meta, "exposure", "type"))},
        )
        obs.issues = validate_observation(obs)
        return obs


register(RomanAdapter())

__all__ = ["RomanAdapter", "DataKind"]
