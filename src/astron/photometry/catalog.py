"""Source catalogue: photometry, morphology, uncertainties, sky positions.

Built on photutils ``SourceCatalog`` (segment photometry and moments) plus
circular-aperture photometry with a local annulus background.

Units: every flux column is in the *image's own unit* (``Observation.unit``),
which is copied into the catalogue metadata. Nothing is converted to
magnitudes or physical fluxes here, because that needs a photometric
zero point that most products express differently.

SNR estimators (named, as in NGRST 0.2.1):

``uncorrelated_err_rss``
    ``segment_flux / sqrt(Σ σ²)`` over unmasked segment pixels, using the
    file's uncertainty plane. Assumes uncorrelated pixels; resampled mosaics
    (JWST i2d, HST drz, Euclid MER) have correlated noise, so this SNR is
    optimistic for them. The ``snr_caveat`` column says so.
``background_rms_approximation``
    ``segment_flux / (median(RMS) × sqrt(area))`` when no uncertainty plane
    exists. It ignores source shot noise.

Positional uncertainty: photutils centroid errors when an uncertainty plane is
given; otherwise the standard approximation σ ≈ FWHM / (2.355 × SNR) per axis,
floored at 0.01 px. The ``pos_err_method`` column records which.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from photutils.aperture import ApertureStats, CircularAnnulus, CircularAperture
from photutils.segmentation import SegmentationImage, SourceCatalog

from astron.models.observation import Observation

SEGMENT_COLUMNS = [
    "label", "x_centroid", "y_centroid", "area", "segment_flux", "max_value", "eccentricity",
    "semimajor_axis", "semiminor_axis", "orientation", "fwhm", "gini", "elongation",
]

COLUMN_DOCS = {
    "label": ("CLASSIFIED", "Segment label, unique only within this run."),
    "x_centroid": ("MEASURED", "Centroid column, 0-based pixel centres."),
    "y_centroid": ("MEASURED", "Centroid row, 0-based pixel centres."),
    "x_err_px": ("DERIVED", "1σ centroid uncertainty along x (pixels)."),
    "y_err_px": ("DERIVED", "1σ centroid uncertainty along y (pixels)."),
    "ra": ("DERIVED", "ICRS right ascension (deg) through the image WCS."),
    "dec": ("DERIVED", "ICRS declination (deg) through the image WCS."),
    "pos_err_arcsec": ("DERIVED", "1σ positional uncertainty (arcsec), centroid only, excludes WCS error."),
    "area": ("MEASURED", "Segment area (pixels)."),
    "segment_flux": ("MEASURED", "Sum of background-subtracted pixels in the segment (image unit × pixel)."),
    "segment_flux_err": ("DERIVED", "Uncertainty of segment_flux from the uncertainty plane."),
    "aper_flux": ("MEASURED", "Circular-aperture flux (radius aper_radius_px), local-annulus background subtracted."),
    "aper_flux_err": ("DERIVED", "Aperture flux uncertainty (uncertainty plane, or annulus RMS)."),
    "max_value": ("MEASURED", "Peak background-subtracted pixel value."),
    "snr": ("DERIVED", "Segment signal-to-noise ratio (see snr_estimator)."),
    "fwhm": ("MEASURED", "Moment-based FWHM of the segment (pixels)."),
    "fwhm_over_psf": ("DERIVED", "Source FWHM divided by the PSF/beam FWHM; < ~0.6 is sharper than the PSF."),
    "eccentricity": ("MEASURED", "Moment eccentricity."),
    "elongation": ("MEASURED", "Semi-major / semi-minor axis."),
    "gini": ("MEASURED", "Gini coefficient of segment pixels (light concentration)."),
    "peak_fraction_over_psf": ("DERIVED", "Peak/segment flux divided by the value for a point source; > 2 is sharper than the PSF."),
    "concentration": ("MEASURED", "aper_flux(r=FWHM) / aper_flux(r=3 FWHM); undefined (NaN) when the outer flux is <= 0."),
    "rank_status": ("CLASSIFIED", "RANKED, or the reason the source was not ranked (low SNR, undefined feature)."),
    "n_masked_pixels": ("MEASURED", "Masked (DQ or non-finite) pixels inside the segment."),
    "touches_edge": ("MEASURED", "Segment touches the image border or a masked region boundary."),
}


def build_catalog(
    obs: Observation,
    image: np.ndarray,
    segm: SegmentationImage,
    mask: np.ndarray,
    rms: np.ndarray,
    psf_fwhm_px: float | None,
) -> tuple[pd.DataFrame, dict]:
    """Measure every segment. Returns the catalogue and a metadata dict."""
    sigma = obs.stddev()
    err_for_photutils = None
    if sigma is not None:
        err_for_photutils = np.where(np.isfinite(sigma) & (sigma > 0), sigma, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cat = SourceCatalog(image, segm, error=err_for_photutils, mask=mask, wcs=None)
        cols = list(SEGMENT_COLUMNS)
        if err_for_photutils is not None:
            cols.append("segment_flux_err")
            # Centroid errors exist from photutils 3.1 (Python >= 3.12); otherwise the
            # PSF-width / SNR estimate below is used and recorded in pos_err_method.
            if hasattr(SourceCatalog, "x_centroid_err"):
                cols += ["x_centroid_err", "y_centroid_err"]
        frame = cat.to_table(columns=cols).to_pandas()
    for column in frame.columns:
        frame[column] = pd.to_numeric(frame[column], errors="coerce")

    labels = frame["label"].to_numpy(dtype=int)
    seg = np.asarray(segm.data)
    # per-segment masked pixel counts and edge contact (vectorised with bincount)
    nlab = int(seg.max()) + 1
    masked_counts = np.bincount(seg[mask & (seg > 0)], minlength=nlab)
    frame["n_masked_pixels"] = masked_counts[labels]
    border = np.zeros_like(seg, dtype=bool)
    border[0, :] = border[-1, :] = border[:, 0] = border[:, -1] = True
    near_mask = _dilate(mask)
    edge_labels = np.unique(seg[(border | near_mask) & (seg > 0)])
    frame["touches_edge"] = np.isin(labels, edge_labels)

    flux = frame["segment_flux"].to_numpy(dtype=float)
    if sigma is not None:
        sig2 = np.where(np.isfinite(sigma) & ~mask, sigma.astype(float) ** 2, 0.0)
        rss = np.sqrt(np.bincount(seg.ravel(), weights=sig2.ravel(), minlength=nlab))[labels]
        with np.errstate(divide="ignore", invalid="ignore"):
            frame["snr"] = np.where(rss > 0, flux / rss, np.nan)
        estimator = "uncorrelated_err_rss"
    else:
        rms_sum = np.bincount(seg.ravel(), weights=np.where(np.isfinite(rms), rms, 0).ravel(), minlength=nlab)[labels]
        area = frame["area"].to_numpy(dtype=float)
        mean_rms = np.where(area > 0, rms_sum / np.maximum(area, 1), np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            frame["snr"] = flux / (mean_rms * np.sqrt(area))
        estimator = "background_rms_approximation"

    correlated = obs.product_level in {"3", "drizzled", "MER"} or obs.beam is not None
    frame["snr_caveat"] = "correlated noise: SNR optimistic" if correlated else ""

    # Positional uncertainty
    if "x_centroid_err" in frame and frame["x_centroid_err"].notna().any():
        frame["x_err_px"] = frame["x_centroid_err"].clip(lower=0.01)
        frame["y_err_px"] = frame["y_centroid_err"].clip(lower=0.01)
        frame["pos_err_method"] = "photutils centroid error from uncertainty plane"
        frame = frame.drop(columns=["x_centroid_err", "y_centroid_err"])
    else:
        width = psf_fwhm_px if psf_fwhm_px else frame["fwhm"]
        approx = (width / (GAUSS_FWHM * frame["snr"].clip(lower=1.0))).clip(lower=0.01)
        frame["x_err_px"] = approx
        frame["y_err_px"] = approx
        frame["pos_err_method"] = "FWHM/(2.355*SNR) approximation"

    # Aperture photometry at r = FWHM, concentration r=FWHM vs 3 FWHM
    r_ap = float(psf_fwhm_px) if psf_fwhm_px else float(np.nanmedian(frame["fwhm"])) if len(frame) else 3.0
    r_ap = max(r_ap, 1.5)
    frame["aper_radius_px"] = r_ap
    xy = frame[["x_centroid", "y_centroid"]].to_numpy(dtype=float)
    good = np.isfinite(xy).all(axis=1)
    frame["aper_flux"] = np.nan
    frame["aper_flux_err"] = np.nan
    frame["concentration"] = np.nan
    if good.any():
        inner, outer, err_ap = _aperture(image, mask, err_for_photutils, rms, xy[good], r_ap)
        frame.loc[good, "aper_flux"] = inner
        frame.loc[good, "aper_flux_err"] = err_ap
        with np.errstate(divide="ignore", invalid="ignore"):
            frame.loc[good, "concentration"] = np.where(outer > 0, inner / outer, np.nan)

    if psf_fwhm_px:
        frame["fwhm_over_psf"] = frame["fwhm"] / psf_fwhm_px
        # Peak fraction of a Gaussian PSF sampled at the pixel centre: 1/(1.1331 FWHM^2), capped at 1.
        expected_pf = min(1.0, 1.0 / (1.1331 * psf_fwhm_px**2))
        with np.errstate(divide="ignore", invalid="ignore"):
            pf = frame["max_value"] / frame["segment_flux"].where(frame["segment_flux"] > 0)
        frame["peak_fraction_over_psf"] = pf / expected_pf
    else:
        frame["fwhm_over_psf"] = np.nan
        frame["peak_fraction_over_psf"] = np.nan

    ra, dec = obs.pixel_to_world(frame["x_centroid"].to_numpy(), frame["y_centroid"].to_numpy())
    frame["ra"], frame["dec"] = ra, dec
    scale = obs.pixel_scale_or_none()
    frame["pos_err_arcsec"] = (np.hypot(frame["x_err_px"], frame["y_err_px"]) / np.sqrt(2) * scale) if scale else np.nan
    meta = {
        "snr_estimator": estimator,
        "flux_unit": obs.unit,
        "flux_unit_note": "Fluxes are in the image unit summed over pixels; no zero point applied.",
        "aperture_radius_px": r_ap,
        "column_docs": COLUMN_DOCS,
        "correlated_noise_warning": correlated,
    }
    return frame.reset_index(drop=True), meta


GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))


def _dilate(mask: np.ndarray) -> np.ndarray:
    from scipy.ndimage import binary_dilation

    return binary_dilation(np.asarray(mask, dtype=bool), iterations=1)


def _aperture(image, mask, err, rms, xy, r):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ap = CircularAperture(xy, r=r)
        ap3 = CircularAperture(xy, r=3 * r)
        ann = CircularAnnulus(xy, r_in=4 * r, r_out=6 * r)
        bkg = ApertureStats(image, ann, mask=mask, sigma_clip=None).median
        bkg_std = ApertureStats(image, ann, mask=mask, sigma_clip=None).std
        bkg = np.where(np.isfinite(bkg), bkg, 0.0)
        st = ApertureStats(image, ap, error=err, mask=mask, local_bkg=bkg)
        st3 = ApertureStats(image, ap3, mask=mask, local_bkg=bkg)
        inner = np.asarray(st.sum, dtype=float)
        outer = np.asarray(st3.sum, dtype=float)
        if err is not None:
            e = np.asarray(st.sum_err, dtype=float)
        else:
            e = np.asarray(bkg_std, dtype=float) * np.sqrt(np.asarray(st.sum_aper_area.value, dtype=float))
    return inner, outer, e
