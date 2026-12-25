"""Empirical PSF width measured from stars in the image.

Instrument reference FWHM values (``achird.adapters.reference``) are
approximate and position-independent. When an image contains enough bright,
isolated, unflagged, compact sources, their median FWHM is a better guide for
the detection kernel and for the artefact sharpness test. This addresses
NGRST audit finding A-09 (one fixed 1.2 px kernel for every filter).

Method: from a first-pass catalogue keep sources with SNR ≥ 20, no masked
pixel in their segment, not touching the edge, nearest-neighbour distance
≥ 8×(provisional FWHM), and the lower half of the photutils ``fwhm``
distribution (to exclude galaxies). Report the median and the
median-absolute-deviation scatter. At least 5 stars are required, otherwise
the measurement is ``None`` and the caller falls back to the reference value.

Limitations: a Gaussian-moment FWHM underestimates the width of PSFs with
strong wings (e.g. JWST diffraction spikes) and is biased for undersampled
PSFs (FWHM < ~2 px). It is used to size kernels, not as a PSF model.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from achird.models.observation import SourcedValue


def measure_psf_fwhm(catalog: pd.DataFrame, pixel_scale_arcsec: float | None,
                     min_stars: int = 5, min_snr: float = 20.0) -> tuple[SourcedValue, dict]:
    info: dict = {"method": "median photutils moment FWHM of bright isolated compact sources",
                  "n_stars": 0}
    needed = {"fwhm", "snr", "x_centroid", "y_centroid"}
    if catalog is None or catalog.empty or not needed <= set(catalog.columns):
        info["status"] = "NOT_MEASURED: catalogue lacks required columns"
        return SourcedValue(None), info
    frame = catalog[np.isfinite(catalog["fwhm"]) & np.isfinite(catalog["snr"]) & (catalog["snr"] >= min_snr)]
    if "n_masked_pixels" in frame:
        frame = frame[frame["n_masked_pixels"] == 0]
    if len(frame) < min_stars:
        info["status"] = f"NOT_MEASURED: only {len(frame)} sources with SNR >= {min_snr}"
        return SourcedValue(None), info
    provisional = float(np.median(frame["fwhm"]))
    xy = catalog[["x_centroid", "y_centroid"]].to_numpy(dtype=float)
    xy = xy[np.isfinite(xy).all(axis=1)]
    tree = cKDTree(xy)
    dist, _ = tree.query(frame[["x_centroid", "y_centroid"]].to_numpy(dtype=float), k=2)
    isolated = frame[dist[:, 1] >= 8 * provisional]
    if len(isolated) < min_stars:
        isolated = frame
    compact = isolated[isolated["fwhm"] <= np.median(isolated["fwhm"])]
    if len(compact) < min_stars:
        compact = isolated.nsmallest(min_stars, "fwhm")
    fwhm_px = float(np.median(compact["fwhm"]))
    mad = float(np.median(np.abs(compact["fwhm"] - fwhm_px)) * 1.4826)
    info.update(status="MEASURED", n_stars=int(len(compact)), fwhm_px=fwhm_px, scatter_px=mad)
    if pixel_scale_arcsec:
        return SourcedValue(fwhm_px * pixel_scale_arcsec, "measured from stars in this image",
                            f"{len(compact)} stars, scatter {mad:.2f} px"), info
    return SourcedValue(None, "measured in pixels only (no pixel scale)"), info
