"""The shared representation of one two-dimensional astronomical image.

Design rules (mandate section 6.1):

* Missing information stays ``None``. Nothing is filled with a default value.
* The uncertainty plane keeps its original meaning (standard deviation,
  variance, or inverse variance) in :attr:`Observation.uncertainty_type`. A
  conversion is computed on request by :meth:`Observation.stddev` and is never
  stored over the original.
* Units are copied from the file. When a file has no unit the field is
  ``None`` and :attr:`unit_note` explains why; no unit is assumed.
* Arrays are made read-only after construction, so analysis steps cannot
  modify the original pixels in place. Every processing step works on a copy.
* :attr:`data_kind` is assigned by the adapter from file metadata and is never
  upgraded from a filename.

Time series and spectra have their own models (``achird.models.timeseries``,
``achird.models.spectrum``); they are not forced into this class.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from achird.core.dq import DQDictionary
from achird.core.errors import InvalidDataError
from achird.core.provenance import ProvenanceRecord
from achird.core.vocabulary import DataKind

UNCERTAINTY_TYPES = ("STDDEV", "VARIANCE", "INVERSE_VARIANCE")


@dataclass(frozen=True)
class SourcedValue:
    """A scalar plus where it came from (e.g. ``'header PIXAR_A2'``)."""

    value: float | None
    source: str | None = None
    note: str | None = None

    @property
    def known(self) -> bool:
        return self.value is not None and np.isfinite(self.value)

    def to_dict(self) -> dict[str, Any]:
        return {"value": self.value, "source": self.source, "note": self.note}


MISSING = SourcedValue(None, None, None)


@dataclass(frozen=True)
class Beam:
    """Interferometric synthesised beam (FWHM major/minor axis, position angle)."""

    major_arcsec: float
    minor_arcsec: float
    pa_deg: float

    def area_sr(self) -> float:
        """Gaussian beam solid angle, pi * bmaj * bmin / (4 ln 2)."""
        rad = np.pi / 180.0 / 3600.0
        return float(np.pi * self.major_arcsec * rad * self.minor_arcsec * rad / (4 * np.log(2)))


@dataclass
class ValidationIssue:
    severity: str  # INFO | WARNING | ERROR
    code: str
    message: str

    def to_dict(self) -> dict[str, str]:
        return {"severity": self.severity, "code": self.code, "message": self.message}


@dataclass
class Observation:
    science: np.ndarray
    observatory: str
    data_kind: DataKind
    provenance: ProvenanceRecord
    uncertainty: np.ndarray | None = None
    uncertainty_type: str | None = None
    dq: np.ndarray | None = None
    dq_dictionary: DQDictionary | None = None
    wcs: Any | None = None
    wcs_kind: str = "NONE"
    unit: str | None = None
    unit_note: str | None = None
    instrument: str | None = None
    detector: str | None = None
    filter_name: str | None = None
    observation_id: str | None = None
    observation_date: str | None = None
    exposure_time_s: float | None = None
    product_level: str | None = None
    product_type: str | None = None
    calibration: dict[str, Any] = field(default_factory=dict)
    pixel_scale_arcsec: SourcedValue = MISSING
    psf_fwhm_arcsec: SourcedValue = MISSING
    beam: Beam | None = None
    wavelength_um: SourcedValue = MISSING
    metadata: dict[str, Any] = field(default_factory=dict)
    extra_planes: dict[str, np.ndarray] = field(default_factory=dict)
    data_kind_note: str = ""
    issues: list[ValidationIssue] = field(default_factory=list)

    def __post_init__(self) -> None:
        science = np.asarray(self.science)
        if science.ndim != 2:
            raise InvalidDataError(f"Observation science array must be 2-D, got {science.shape}.")
        if science.size == 0 or not np.isfinite(science).any():
            raise InvalidDataError("Science array has no finite pixels.")
        if not isinstance(self.data_kind, DataKind):
            self.data_kind = DataKind(self.data_kind)
        if self.uncertainty is not None:
            if self.uncertainty_type not in UNCERTAINTY_TYPES:
                raise InvalidDataError(
                    f"uncertainty_type must be one of {UNCERTAINTY_TYPES} when an "
                    f"uncertainty plane is given, got {self.uncertainty_type!r}."
                )
            if np.shape(self.uncertainty) != science.shape:
                raise InvalidDataError("Uncertainty plane shape does not match science.")
        elif self.uncertainty_type is not None:
            raise InvalidDataError("uncertainty_type set without an uncertainty plane.")
        if self.dq is not None:
            dq = np.asarray(self.dq)
            if dq.shape != science.shape:
                raise InvalidDataError("DQ plane shape does not match science.")
            if dq.dtype.kind not in "ui":
                raise InvalidDataError("DQ plane must be an integer array.")
        for name, plane in self.extra_planes.items():
            if np.ndim(plane) == 2 and np.shape(plane) != science.shape:
                raise InvalidDataError(f"Extra plane {name!r} shape does not match science.")
        self.science = _readonly(science)
        self.uncertainty = _readonly(self.uncertainty)
        self.dq = _readonly(self.dq)
        self.extra_planes = {k: _readonly(v) for k, v in self.extra_planes.items()}

    # ------------------------------------------------------------------ views
    @property
    def shape(self) -> tuple[int, int]:
        return int(self.science.shape[0]), int(self.science.shape[1])

    @property
    def has_celestial_wcs(self) -> bool:
        return self.wcs is not None and self.wcs_kind != "NONE"

    def stddev(self) -> np.ndarray | None:
        """Per-pixel 1-sigma uncertainty, or ``None`` when the file has none.

        Variance → sqrt; inverse variance → 1/sqrt. Non-positive variances and
        inverse variances become NaN (not 0, not infinity).
        """
        if self.uncertainty is None:
            return None
        values = np.asarray(self.uncertainty, dtype=np.float64)
        if self.uncertainty_type == "STDDEV":
            return values.copy()
        with np.errstate(divide="ignore", invalid="ignore"):
            if self.uncertainty_type == "VARIANCE":
                out = np.where(values >= 0, np.sqrt(values), np.nan)
            else:
                out = np.where(values > 0, 1.0 / np.sqrt(values), np.nan)
        return out

    def pixel_scale_or_none(self) -> float | None:
        return self.pixel_scale_arcsec.value if self.pixel_scale_arcsec.known else None

    def resolution_fwhm_arcsec(self) -> SourcedValue:
        """PSF FWHM, or the geometric-mean beam FWHM for interferometric images."""
        if self.psf_fwhm_arcsec.known:
            return self.psf_fwhm_arcsec
        if self.beam is not None:
            return SourcedValue(
                float(np.sqrt(self.beam.major_arcsec * self.beam.minor_arcsec)),
                "synthesised beam (geometric mean of BMAJ, BMIN)",
            )
        return MISSING

    def resolution_fwhm_px(self) -> float | None:
        fwhm = self.resolution_fwhm_arcsec()
        scale = self.pixel_scale_or_none()
        if not fwhm.known or scale is None or scale <= 0:
            return None
        return float(fwhm.value) / scale

    def pixel_to_world(self, x, y):
        """0-based pixel centres to ``(ra_deg, dec_deg)`` arrays (NaN where invalid)."""
        x = np.atleast_1d(np.asarray(x, dtype=float))
        y = np.atleast_1d(np.asarray(y, dtype=float))
        ra = np.full(x.shape, np.nan)
        dec = np.full(x.shape, np.nan)
        if not self.has_celestial_wcs:
            return ra, dec
        good = np.isfinite(x) & np.isfinite(y)
        if not good.any():
            return ra, dec
        sky = self.wcs.pixel_to_world(x[good], y[good])
        sky = sky[0] if isinstance(sky, (list, tuple)) else sky
        icrs = sky.icrs
        ra[good] = np.asarray(icrs.ra.deg, dtype=float)
        dec[good] = np.asarray(icrs.dec.deg, dtype=float)
        return ra, dec

    def world_to_pixel(self, ra_deg, dec_deg):
        import astropy.units as u
        from astropy.coordinates import SkyCoord

        if not self.has_celestial_wcs:
            raise InvalidDataError("Observation has no celestial WCS.")
        coord = SkyCoord(np.atleast_1d(ra_deg) * u.deg, np.atleast_1d(dec_deg) * u.deg)
        x, y = self.wcs.world_to_pixel(coord)
        return np.asarray(x, dtype=float), np.asarray(y, dtype=float)

    def contains(self, ra_deg: float, dec_deg: float, margin_px: float = 0.0) -> bool:
        """True when the sky position falls on a finite pixel of this image."""
        try:
            x, y = self.world_to_pixel(ra_deg, dec_deg)
        except InvalidDataError:
            return False
        x0, y0 = float(x[0]), float(y[0])
        ny, nx = self.shape
        if not (np.isfinite(x0) and np.isfinite(y0)):
            return False
        if not (-0.5 + margin_px <= x0 < nx - 0.5 - margin_px and -0.5 + margin_px <= y0 < ny - 0.5 - margin_px):
            return False
        return bool(np.isfinite(self.science[int(round(y0)), int(round(x0))]))

    def summary(self) -> dict[str, Any]:
        """JSON-ready description of everything except the pixel arrays."""
        finite = np.isfinite(self.science)
        return {
            "observatory": self.observatory,
            "instrument": self.instrument,
            "detector": self.detector,
            "filter": self.filter_name,
            "observation_id": self.observation_id,
            "observation_date": self.observation_date,
            "exposure_time_s": self.exposure_time_s,
            "product_level": self.product_level,
            "product_type": self.product_type,
            "data_kind": self.data_kind.value,
            "data_kind_note": self.data_kind_note,
            "shape": list(self.shape),
            "finite_fraction": float(finite.mean()),
            "unit": self.unit,
            "unit_note": self.unit_note,
            "uncertainty_type": self.uncertainty_type,
            "uncertainty_status": "PRESENT" if self.uncertainty is not None else "ABSENT",
            "dq_status": "PRESENT" if self.dq is not None else "ABSENT",
            "dq_dictionary": None if self.dq_dictionary is None else self.dq_dictionary.name,
            "dq_dictionary_source": None if self.dq_dictionary is None else self.dq_dictionary.source,
            "wcs_kind": self.wcs_kind,
            "pixel_scale_arcsec": self.pixel_scale_arcsec.to_dict(),
            "psf_fwhm_arcsec": self.psf_fwhm_arcsec.to_dict(),
            "beam": None if self.beam is None else {
                "major_arcsec": self.beam.major_arcsec,
                "minor_arcsec": self.beam.minor_arcsec,
                "pa_deg": self.beam.pa_deg,
            },
            "wavelength_um": self.wavelength_um.to_dict(),
            "calibration": self.calibration,
            "extra_planes": sorted(self.extra_planes),
            "provenance": self.provenance.to_dict(),
            "issues": [issue.to_dict() for issue in self.issues],
        }


def _readonly(array):
    if array is None:
        return None
    out = np.asarray(array)
    if out.flags.writeable:
        out = out.view()
        out.flags.writeable = False
    return out


def validate_observation(obs: Observation) -> list[ValidationIssue]:
    """Checks that do not depend on the instrument. Adapters add their own."""
    issues: list[ValidationIssue] = []
    finite = np.isfinite(obs.science)
    frac = float(finite.mean())
    if frac < 0.5:
        issues.append(ValidationIssue("WARNING", "PIX-FINITE", f"Only {frac:.1%} of science pixels are finite."))
    if obs.unit is None:
        issues.append(ValidationIssue("WARNING", "UNIT-MISSING", obs.unit_note or "No unit in file; none assumed."))
    if obs.uncertainty is None:
        issues.append(ValidationIssue("INFO", "UNC-MISSING", "No uncertainty plane. SNR will use a background-RMS approximation, labelled as such."))
    else:
        sigma = obs.stddev()
        good = np.isfinite(sigma) & finite
        if good.any() and np.any(sigma[good] <= 0):
            n = int(np.count_nonzero(sigma[good] <= 0))
            issues.append(ValidationIssue("WARNING", "UNC-NONPOSITIVE", f"{n} finite pixels have non-positive uncertainty."))
    if obs.dq is None:
        issues.append(ValidationIssue("INFO", "DQ-MISSING", "No DQ plane. Missing DQ is not treated as all-good; artefact checks that need DQ are NOT_EVALUATED."))
    elif obs.dq_dictionary is None:
        issues.append(ValidationIssue("WARNING", "DQ-UNDOCUMENTED", "DQ plane has no flag dictionary; bits are treated as opaque."))
    if not obs.has_celestial_wcs:
        issues.append(ValidationIssue("WARNING", "WCS-MISSING", "No celestial WCS. Sky coordinates and catalogue cross-matching are unavailable."))
    if obs.data_kind == DataKind.SYNTHETIC:
        issues.append(ValidationIssue("INFO", "SYNTHETIC", "Synthetic data. Results are software demonstrations, not observations."))
    if not obs.pixel_scale_arcsec.known and obs.has_celestial_wcs:
        issues.append(ValidationIssue("INFO", "SCALE-MISSING", "Pixel scale could not be determined."))
    return issues
