"""One-dimensional spectra and three-dimensional spectral cubes.

Spectral data are not forced into the image interface. The spectral axis
keeps its physical type (wavelength, frequency, or velocity) and unit as read
from the file. Radio cubes keep their synthesised beam and brightness unit
(usually Jy/beam); ACHIRD never converts Jy/beam to Jy/pixel implicitly.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from achird.core.errors import InvalidDataError
from achird.core.provenance import ProvenanceRecord
from achird.core.vocabulary import DataKind
from achird.models.observation import Beam


@dataclass
class Spectrum1D:
    spectral_axis: np.ndarray
    flux: np.ndarray
    observatory: str
    data_kind: DataKind
    provenance: ProvenanceRecord
    spectral_unit: str | None = None
    spectral_type: str | None = None  # WAVELENGTH | FREQUENCY | VELOCITY
    flux_unit: str | None = None
    flux_err: np.ndarray | None = None
    mask: np.ndarray | None = None  # True = bad
    instrument: str | None = None
    target: str | None = None
    ra_deg: float | None = None
    dec_deg: float | None = None
    redshift: float | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.spectral_axis = np.asarray(self.spectral_axis, dtype=np.float64)
        self.flux = np.asarray(self.flux, dtype=np.float64)
        if self.spectral_axis.ndim != 1 or self.flux.shape != self.spectral_axis.shape:
            raise InvalidDataError("Spectral axis and flux must be equal-length 1-D arrays.")
        if self.flux_err is not None:
            self.flux_err = np.asarray(self.flux_err, dtype=np.float64)
            if self.flux_err.shape != self.flux.shape:
                raise InvalidDataError("flux_err length does not match flux.")
        if self.mask is not None:
            self.mask = np.asarray(self.mask, dtype=bool)
            if self.mask.shape != self.flux.shape:
                raise InvalidDataError("mask length does not match flux.")
        if not isinstance(self.data_kind, DataKind):
            self.data_kind = DataKind(self.data_kind)

    def good(self) -> np.ndarray:
        good = np.isfinite(self.spectral_axis) & np.isfinite(self.flux)
        if self.mask is not None:
            good &= ~self.mask
        return good

    def summary(self) -> dict[str, Any]:
        good = self.good()
        axis = self.spectral_axis[good]
        return {
            "observatory": self.observatory,
            "instrument": self.instrument,
            "target": self.target,
            "n_channels": int(self.flux.size),
            "n_good": int(good.sum()),
            "spectral_range": [float(axis.min()), float(axis.max())] if axis.size else None,
            "spectral_unit": self.spectral_unit,
            "spectral_type": self.spectral_type,
            "flux_unit": self.flux_unit,
            "flux_err_status": "PRESENT" if self.flux_err is not None else "ABSENT",
            "data_kind": self.data_kind.value,
            "provenance": self.provenance.to_dict(),
        }


@dataclass
class SpectralCube:
    """Data cube ordered (spectral, y, x) after degenerate axes are removed."""

    data: np.ndarray
    spectral_axis: np.ndarray
    observatory: str
    data_kind: DataKind
    provenance: ProvenanceRecord
    spectral_unit: str | None = None
    spectral_type: str | None = None
    brightness_unit: str | None = None
    celestial_wcs: Any | None = None
    beam: Beam | None = None
    rest_frequency_hz: float | None = None
    instrument: str | None = None
    target: str | None = None
    pixel_scale_arcsec: float | None = None
    primary_beam_corrected: bool | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        self.data = np.asarray(self.data)
        if self.data.ndim != 3:
            raise InvalidDataError(f"Spectral cube must be 3-D (spectral, y, x), got {self.data.shape}.")
        self.spectral_axis = np.asarray(self.spectral_axis, dtype=np.float64)
        if self.spectral_axis.shape != (self.data.shape[0],):
            raise InvalidDataError("Spectral axis length does not match cube depth.")
        if not isinstance(self.data_kind, DataKind):
            self.data_kind = DataKind(self.data_kind)
        self.data.flags.writeable = False

    @property
    def shape(self) -> tuple[int, int, int]:
        return tuple(int(n) for n in self.data.shape)  # type: ignore[return-value]

    def channel_width(self) -> float:
        diffs = np.diff(self.spectral_axis)
        return float(np.median(np.abs(diffs))) if diffs.size else float("nan")

    def summary(self) -> dict[str, Any]:
        return {
            "observatory": self.observatory,
            "instrument": self.instrument,
            "target": self.target,
            "shape_spectral_y_x": list(self.shape),
            "spectral_range": [float(np.nanmin(self.spectral_axis)), float(np.nanmax(self.spectral_axis))],
            "spectral_unit": self.spectral_unit,
            "spectral_type": self.spectral_type,
            "channel_width": self.channel_width(),
            "brightness_unit": self.brightness_unit,
            "beam": None if self.beam is None else vars(self.beam),
            "rest_frequency_hz": self.rest_frequency_hz,
            "pixel_scale_arcsec": self.pixel_scale_arcsec,
            "primary_beam_corrected": self.primary_beam_corrected,
            "data_kind": self.data_kind.value,
            "provenance": self.provenance.to_dict(),
        }
