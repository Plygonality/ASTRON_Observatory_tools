"""Threshold segmentation with deblending.

Ported from NGRST-Discovery-Toolkit ``ngrst/detect.py``: the image is
optionally convolved with a normalised Gaussian kernel and the per-pixel
threshold is ``threshold_sigma × RMS × ||kernel||₂``, which keeps the
threshold at ``threshold_sigma`` times the *filtered* noise for white noise.
The catalogue is measured on the unsmoothed image.

Kernel choice (fixes audit A-09): the kernel FWHM equals the resolution of
the observation (measured PSF → file/reference PSF → synthesised beam), in
pixels. If none is known the legacy 1.2 px sigma (≈2.8 px FWHM) is used and
the run record says ``kernel_source = 'fallback'``.

Interferometric images (an observation with a beam) are already convolved
with the beam and their noise is correlated, so no extra kernel is applied
and ``n_pixels`` is raised to half a beam area. The white-noise threshold
scaling does not hold for correlated noise; thresholds on radio images are
therefore approximate, and this is written into the run record.
"""

from __future__ import annotations

import inspect
import warnings
from dataclasses import dataclass

import numpy as np
from astropy.convolution import Gaussian2DKernel, convolve
from photutils.segmentation import SegmentationImage, deblend_sources, detect_sources
from photutils.utils.exceptions import NoDetectionsWarning

from achird.models.observation import Observation

_DEBLEND_PARAMS = set(inspect.signature(deblend_sources).parameters)
GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))
FALLBACK_KERNEL_SIGMA = 1.2


@dataclass
class DetectionSettings:
    threshold_sigma: float = 3.0
    n_pixels: int = 5
    kernel_fwhm_px: float | None = None
    kernel_source: str = "fallback"
    deblend: bool = True
    deblend_contrast: float = 0.005
    noise_note: str = "white-noise threshold scaling"

    def to_dict(self) -> dict:
        return dict(self.__dict__)


def settings_for(obs: Observation, threshold_sigma: float = 3.0, n_pixels: int | None = None,
                 kernel_fwhm_px: float | None = None, measured_fwhm_px: float | None = None) -> DetectionSettings:
    """Choose kernel and minimum area from what is known about the observation."""
    if obs.beam is not None and obs.pixel_scale_or_none():
        scale = obs.pixel_scale_or_none()
        beam_area_px = np.pi * obs.beam.major_arcsec * obs.beam.minor_arcsec / (4 * np.log(2)) / scale**2
        return DetectionSettings(
            threshold_sigma=threshold_sigma,
            n_pixels=n_pixels or max(3, int(np.ceil(0.5 * beam_area_px))),
            kernel_fwhm_px=None,
            kernel_source="none (image already beam-convolved)",
            noise_note="correlated noise over the beam; threshold scaling is approximate",
        )
    if kernel_fwhm_px is not None:
        fwhm, source = kernel_fwhm_px, "user"
    elif measured_fwhm_px is not None:
        fwhm, source = measured_fwhm_px, "measured PSF"
    elif obs.resolution_fwhm_px() is not None:
        fwhm, source = obs.resolution_fwhm_px(), f"observation PSF ({obs.psf_fwhm_arcsec.source})"
    else:
        fwhm, source = FALLBACK_KERNEL_SIGMA * GAUSS_FWHM, "fallback (no PSF information)"
    fwhm = max(float(fwhm), 1.0)
    default_npix = max(3, int(np.ceil(0.5 * np.pi * (fwhm / 2.0) ** 2)))
    return DetectionSettings(threshold_sigma=threshold_sigma, n_pixels=n_pixels or default_npix,
                             kernel_fwhm_px=fwhm, kernel_source=source)


def detection_image(image: np.ndarray, mask: np.ndarray, rms: np.ndarray,
                    settings: DetectionSettings) -> tuple[np.ndarray, np.ndarray]:
    if not settings.kernel_fwhm_px:
        return np.asarray(image, dtype=np.float64), settings.threshold_sigma * rms
    sigma = settings.kernel_fwhm_px / GAUSS_FWHM
    kernel = Gaussian2DKernel(x_stddev=sigma)
    kernel.normalize()
    scale = float(np.sqrt(np.sum(np.asarray(kernel.array) ** 2)))
    working = np.array(image, dtype=np.float64, copy=True)
    bad = np.asarray(mask, dtype=bool) | ~np.isfinite(working)
    working[bad] = np.nan  # interpolated by convolve, not treated as zero-valued sky
    smoothed = convolve(working, kernel, boundary="extend", nan_treatment="interpolate",
                        normalize_kernel=True, preserve_nan=False)
    return np.asarray(smoothed, dtype=np.float64), settings.threshold_sigma * rms * scale


def detect(image: np.ndarray, mask: np.ndarray, rms: np.ndarray,
           settings: DetectionSettings) -> SegmentationImage | None:
    """Segment sources. Returns ``None`` when nothing is above threshold."""
    det, threshold = detection_image(image, mask, rms, settings)
    det = np.where(np.isfinite(det), det, 0.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", NoDetectionsWarning)
        segm = detect_sources(det, threshold, n_pixels=int(settings.n_pixels), mask=np.asarray(mask, dtype=bool))
        if segm is None:
            return None
        if settings.deblend and segm.n_labels > 0:
            kwargs = {} if "n_threads" in _DEBLEND_PARAMS else {"progress_bar": False}
            segm = deblend_sources(det, segm, n_pixels=int(settings.n_pixels),
                                   contrast=settings.deblend_contrast, **kwargs)
    return segm
