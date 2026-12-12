"""End-to-end image analysis: mask → background → detect → measure → rank → select.

Order of operations (each step recorded in the run record):

1. DQ mask from the observation's own flag dictionary and the chosen policy.
2. Background (Background2D) → first detection → source-masked background refit.
3. First catalogue → empirical PSF FWHM from bright isolated compact sources.
4. Final detection with a kernel matched to the measured (or reference) PSF.
5. Final catalogue: segment + aperture photometry, morphology, uncertainties, RA/Dec.
6. Anomaly ensemble ranks and rule flags → candidate selection with reasons.

Nothing in this module modifies the observation; the background-subtracted
image is a new array.
"""

from __future__ import annotations

import logging
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from astron.anomaly.ensemble import AnomalyConfig, score, select_candidates
from astron.core.dq import applied_policy, quality_mask
from astron.core.errors import InvalidDataError
from astron.core.provenance import software_versions, utc_now
from astron.core.vocabulary import SCIENTIFIC_DISCLAIMER
from astron.detection.sources import DetectionSettings, detect, settings_for
from astron.models.observation import Observation
from astron.photometry.catalog import build_catalog
from astron.processing.background import BackgroundResult, estimate_background, subtract_background
from astron.processing.psf import measure_psf_fwhm

logger = logging.getLogger(__name__)


@dataclass
class AnalysisConfig:
    dq_policy: str = "DEFAULT"
    threshold_sigma: float = 3.0
    n_pixels: int | None = None
    kernel_fwhm_px: float | None = None
    background_box: int | None = None
    refine_background: bool = True
    measure_psf: bool = True
    deblend: bool = True
    anomaly: AnomalyConfig = field(default_factory=AnomalyConfig)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> AnalysisConfig:
        data = dict(data)
        anomaly = AnomalyConfig(**data.pop("anomaly", {}))
        return cls(anomaly=anomaly, **data)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class AnalysisResult:
    observation: Observation
    catalog: pd.DataFrame
    candidates: pd.DataFrame
    image: np.ndarray
    mask: np.ndarray
    background: BackgroundResult
    segmentation: Any
    run_record: dict[str, Any]

    def write(self, output_dir: str | Path, cutouts: int = 25) -> dict[str, Path]:
        from astron.reporting.analysis_outputs import write_analysis_outputs

        return write_analysis_outputs(self, Path(output_dir), n_cutouts=cutouts)


def analyze(source: Observation | str | Path, config: AnalysisConfig | None = None,
            output_dir: str | Path | None = None, adapter: str | None = None) -> AnalysisResult:
    """Run the image pipeline on an Observation or a file path."""
    config = config or AnalysisConfig()
    if not isinstance(source, Observation):
        from astron.adapters.base import open_dataset

        source = open_dataset(source, adapter=adapter)
        if not isinstance(source, Observation):
            raise InvalidDataError(
                f"{type(source).__name__} is not a 2-D image. Use 'astron timeseries' for light curves "
                "and 'astron spectrum' for spectra and cubes."
            )
    obs = source
    t0 = time.time()
    logger.info("Analysing %s (%s, %s)", obs.provenance.filename, obs.observatory, obs.data_kind.value)
    mask = quality_mask(obs.science, obs.dq, obs.dq_dictionary, config.dq_policy)
    if mask.all():
        raise InvalidDataError("Every pixel is masked by the DQ policy; nothing to analyse.")

    bkg = estimate_background(obs.science, mask, config.background_box)
    image = subtract_background(obs.science, bkg)
    pre = settings_for(obs, config.threshold_sigma, config.n_pixels, config.kernel_fwhm_px)
    pre.deblend = config.deblend
    segm = detect(image, mask, bkg.rms, pre)
    if segm is not None and config.refine_background:
        bkg = estimate_background(obs.science, mask, config.background_box, source_mask=segm.make_source_mask(size=5) if hasattr(segm, "make_source_mask") else np.asarray(segm.data) > 0)
        image = subtract_background(obs.science, bkg)
        segm = detect(image, mask, bkg.rms, pre)

    psf_info: dict[str, Any] = {"status": "NOT_ATTEMPTED"}
    measured_px = None
    final = pre
    if segm is not None and config.measure_psf and obs.beam is None and config.kernel_fwhm_px is None:
        first, _ = build_catalog(obs, image, segm, mask, bkg.rms, pre.kernel_fwhm_px)
        measured, psf_info = measure_psf_fwhm(first, obs.pixel_scale_or_none())
        measured_px = psf_info.get("fwhm_px")
        if measured_px:
            final = settings_for(obs, config.threshold_sigma, config.n_pixels, None, measured_fwhm_px=measured_px)
            final.deblend = config.deblend
            if abs(final.kernel_fwhm_px - (pre.kernel_fwhm_px or 0)) / final.kernel_fwhm_px > 0.1:
                segm = detect(image, mask, bkg.rms, final)
    psf_fwhm_px = measured_px or obs.resolution_fwhm_px() or final.kernel_fwhm_px

    if segm is None:
        catalog = pd.DataFrame(columns=["label", "x_centroid", "y_centroid", "segment_flux", "snr", "ra", "dec"])
        cat_meta = {"snr_estimator": None, "flux_unit": obs.unit}
        anomaly_info = {"status": "NOT_SCORED: no detections"}
        candidates = catalog.copy()
        logger.info("No sources detected above threshold. Writing an empty catalogue.")
    else:
        catalog, cat_meta = build_catalog(obs, image, segm, mask, bkg.rms, psf_fwhm_px)
        catalog, anomaly_info = score(catalog, config.anomaly)
        candidates = select_candidates(catalog, config.anomaly) if "anomaly_rank" in catalog else catalog.iloc[0:0]
    logger.info("Detected %d sources; %d selected as candidates.", len(catalog), len(candidates))

    record = {
        "schema": "astron.run_record/1",
        "utc": utc_now(),
        "elapsed_s": round(time.time() - t0, 3),
        "observation": obs.summary(),
        "config": config.to_dict(),
        "dq_policy_applied": applied_policy(config.dq_policy, obs.dq is not None, obs.dq_dictionary),
        "n_masked_pixels": int(mask.sum()),
        "background": bkg.to_dict(),
        "detection": _settings_dict(final),
        "psf_measurement": psf_info,
        "psf_fwhm_px_used": psf_fwhm_px,
        "catalog": {k: v for k, v in cat_meta.items() if k != "column_docs"},
        "column_docs": cat_meta.get("column_docs", {}),
        "anomaly": anomaly_info,
        "n_sources": int(len(catalog)),
        "n_candidates": int(len(candidates)),
        "software": software_versions(),
        "disclaimer": SCIENTIFIC_DISCLAIMER,
    }
    result = AnalysisResult(obs, catalog, candidates, image, mask, bkg, segm, record)
    if output_dir is not None:
        result.write(output_dir)
    return result


def _settings_dict(settings: DetectionSettings) -> dict[str, Any]:
    return settings.to_dict()
