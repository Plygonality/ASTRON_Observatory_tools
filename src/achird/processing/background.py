"""2-D background estimation and subtraction.

Ported from NGRST-Discovery-Toolkit ``ngrst/background.py`` (photutils
``Background2D`` with sigma-clipped median, box size adapted to the frame).
The DQ mask now comes from the observation's own flag dictionary
(:func:`achird.core.dq.quality_mask`) rather than the Roman table.

Assumptions and limitations
---------------------------
* The background varies smoothly on scales larger than the box (default
  1/8 of the short side, capped at 64 px). Extended emission larger than
  the box is partly absorbed into the background model.
* Sources are excluded from the fit by sigma clipping and, on the second
  pass, by the detection segmentation mask.
* For interferometric images the "background" is not sky emission; the
  estimator is used only as a robust zero point and RMS map.
"""

from __future__ import annotations

import inspect
from dataclasses import dataclass

import numpy as np
from astropy.stats import SigmaClip
from photutils.background import Background2D, MedianBackground, StdBackgroundRMS

from achird.core.errors import InvalidDataError

_BKG_PARAMS = set(inspect.signature(Background2D.__init__).parameters)


@dataclass
class BackgroundResult:
    background: np.ndarray
    rms: np.ndarray
    box_size: tuple[int, int]
    filter_size: tuple[int, int]
    method: str = "photutils Background2D, sigma-clipped (3σ) median, std RMS"

    @property
    def median_rms(self) -> float:
        finite = self.rms[np.isfinite(self.rms)]
        return float(np.median(finite)) if finite.size else float("nan")

    def to_dict(self) -> dict:
        return {
            "method": self.method,
            "box_size": list(self.box_size),
            "filter_size": list(self.filter_size),
            "median_background": float(np.nanmedian(self.background)),
            "median_rms": self.median_rms,
        }


def choose_box_size(shape: tuple[int, int], requested: int | None = None) -> tuple[int, int]:
    shorter = int(min(shape))
    box = min(64, max(shorter // 8, 8)) if requested is None else int(requested)
    if shorter < 16 or box < 4 or box >= shorter:
        raise InvalidDataError(f"Image shape {shape} is too small to estimate a background.")
    while box >= 8 and shorter // box < 2:
        box //= 2
    return box, box


def estimate_background(
    data: np.ndarray,
    mask: np.ndarray,
    box_size: int | None = None,
    source_mask: np.ndarray | None = None,
) -> BackgroundResult:
    box = choose_box_size(data.shape, box_size)
    ny, nx = data.shape[0] // box[0], data.shape[1] // box[1]
    filt = (3 if ny >= 3 else 1, 3 if nx >= 3 else 1)
    fit_mask = np.asarray(mask, dtype=bool)
    if source_mask is not None:
        fit_mask = fit_mask | np.asarray(source_mask, dtype=bool)
    working = np.array(data, dtype=np.float64, copy=True)
    working[~np.isfinite(working)] = 0.0  # masked anyway; Background2D rejects NaN outside the mask
    rms_kw = "bkg_rms_estimator" if "bkg_rms_estimator" in _BKG_PARAMS else "bkgrms_estimator"

    def run(fmask, exclude):
        return Background2D(
            working,
            box_size=box,
            filter_size=filt,
            sigma_clip=SigmaClip(sigma=3.0, maxiters=10),
            bkg_estimator=MedianBackground(),
            mask=fmask,
            exclude_percentile=exclude,
            **{rms_kw: StdBackgroundRMS()},
        )

    method = BackgroundResult.method
    # Masked-fraction tolerance per box: photutils' default 10 % for the first
    # pass; source masks in crowded fields cover far more, so the refinement
    # pass accepts boxes up to 50 %, then 80 % masked. If even that fails the
    # unrefined (source-unmasked) estimate is used and recorded.
    attempts = [(fit_mask, 10.0)] if source_mask is None else [(fit_mask, 50.0), (fit_mask, 80.0)]
    attempts.append((np.asarray(mask, dtype=bool), 50.0))
    last_error = None
    for i, (fmask, exclude) in enumerate(attempts):
        try:
            bkg = run(fmask, exclude)
            if exclude != 10.0:
                method += f"; boxes with up to {exclude:g}% masked pixels used"
            if source_mask is not None and i == len(attempts) - 1:
                method += "; source mask too extensive - refinement skipped, sources not masked"
            elif source_mask is not None:
                method += "; detected sources masked (refinement pass)"
            break
        except ValueError as exc:
            last_error = exc
    else:
        raise InvalidDataError(f"Background estimation failed: {last_error}")
    return BackgroundResult(np.asarray(bkg.background, dtype=np.float64),
                            np.asarray(bkg.background_rms, dtype=np.float64), box, filt, method)


def subtract_background(data: np.ndarray, background: BackgroundResult) -> np.ndarray:
    """Return a new array; the input is never modified."""
    return np.asarray(data, dtype=np.float64) - background.background
