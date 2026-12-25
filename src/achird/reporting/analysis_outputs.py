"""Write every output of one image analysis into a directory.

Layout::

    <out>/
      catalog.csv  catalog.ecsv  catalog.fits     all detected sources
      candidates.csv  candidates.ecsv             selected candidates
      inspection.json                             artefact evidence per candidate
      run_record.json                             settings, versions, provenance
      overview.png  cutouts/cand_###.png          figures (data kind stamped)
      report.md  report.html  report.pdf          human-readable report

Raw input files are never written to; outputs go only into ``<out>``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from achird.core.jsonutil import json_safe
from achird.core.provenance import write_json
from achird.reporting import figures
from achird.reporting.document import Document

KEY_COLUMNS = ["x_centroid", "y_centroid", "ra", "dec", "snr", "segment_flux", "aper_flux", "fwhm_over_psf",
               "elongation", "anomaly_rank", "rule_flags", "selection_reasons"]


def table_write(frame: pd.DataFrame, path: Path, fmt: str, meta: dict | None = None) -> Path:
    from astropy.table import Table

    clean = frame.copy()
    for c in clean.columns:
        if clean[c].dtype == object or str(clean[c].dtype).startswith("str"):
            clean[c] = clean[c].astype(str)
        elif clean[c].dtype == bool:
            clean[c] = clean[c].astype(bool)
    t = Table.from_pandas(clean)
    for k, v in (meta or {}).items():
        t.meta[k] = v
    t.write(path, format="ascii.ecsv" if fmt == "ecsv" else "fits", overwrite=True)
    return path


def write_analysis_outputs(result, out: Path, n_cutouts: int = 25) -> dict[str, Path]:
    from achird.validation.inspection import inspect_candidates

    out = Path(out)
    src = result.observation.provenance.path
    if src and out.resolve() == Path(src).resolve().parent:
        from achird.core.errors import InvalidDataError

        raise InvalidDataError("Refusing to write outputs into the folder that holds the input data; "
                               "choose a separate output folder (raw and derived data are kept apart).")
    out.mkdir(parents=True, exist_ok=True)
    (out / "cutouts").mkdir(exist_ok=True)
    obs = result.observation
    meta = {"ASTSRC": obs.provenance.filename, "ASTSHA": obs.provenance.sha256,
            "ASTKIND": obs.data_kind.value, "ASTUNIT": str(obs.unit)}
    paths: dict[str, Path] = {}
    result.catalog.to_csv(out / "catalog.csv", index=False)
    paths["catalog_csv"] = out / "catalog.csv"
    if len(result.catalog):
        paths["catalog_ecsv"] = table_write(result.catalog, out / "catalog.ecsv", "ecsv", meta)
        paths["catalog_fits"] = table_write(result.catalog, out / "catalog.fits", "fits", meta)
    inspections = inspect_candidates(result)
    cands = result.candidates.copy()
    if len(cands):
        cands["review_status"] = [i.status.value for i in inspections]
        cands["artefact_evidence"] = [i.artefact_evidence for i in inspections]
        cands["inspection_codes"] = [";".join(i.codes) for i in inspections]
    cands.to_csv(out / "candidates.csv", index=False)
    paths["candidates_csv"] = out / "candidates.csv"
    if len(cands):
        paths["candidates_ecsv"] = table_write(cands, out / "candidates.ecsv", "ecsv", meta)
    write_json(out / "inspection.json", [i.to_dict() for i in inspections])
    paths["inspection"] = out / "inspection.json"
    record = dict(result.run_record)
    record["outputs_dir"] = str(out.resolve())
    write_json(out / "run_record.json", record)
    paths["run_record"] = out / "run_record.json"
    paths["overview"] = figures.overview(result, out / "overview.png")
    cut_paths = []
    for i, ((_, row), ins) in enumerate(zip(cands.head(n_cutouts).iterrows(), inspections)):
        cut_paths.append(figures.cutout(result, row, out / "cutouts" / f"cand_{i + 1:03d}.png", title=f"#{i + 1}", inspection=ins))
    doc = analysis_document(result, cands, inspections, cut_paths, out)
    paths.update({f"report_{k}": v for k, v in doc.write(out, "report").items()})
    return paths


def analysis_document(result, cands: pd.DataFrame, inspections, cut_paths, out: Path) -> Document:
    obs = result.observation
    rr = result.run_record
    d = Document(f"ACHIRD analysis: {obs.provenance.filename}")
    if obs.data_kind.value != "OBSERVATION":
        d.warn(f"Data kind {obs.data_kind.value}: {obs.data_kind_note or ''}")
    d.h("Observation")
    s = obs.summary()
    d.kv({k: s.get(k) for k in ("observatory", "instrument", "detector", "filter", "product_level", "product_type",
                                "observation_date", "exposure_time_s", "unit", "shape", "wcs_kind", "data_kind")})
    d.kv({"file": obs.provenance.filename, "sha256": obs.provenance.sha256, "adapter": obs.provenance.adapter,
          "pixel scale [arcsec]": obs.pixel_scale_or_none(), "PSF FWHM used [px]": rr.get("psf_fwhm_px_used"),
          "PSF source": (rr.get("psf_measurement") or {}).get("status"),
          "DQ policy": rr.get("dq_policy_applied"), "masked pixels": rr.get("n_masked_pixels")})
    for issue in obs.issues:
        d.warn(f"{issue.severity}: {issue.message}" if hasattr(issue, "severity") else str(issue))
    d.h("Method")
    det = rr.get("detection", {})
    d.p(f"Background: {result.background.method}; box {result.background.box_size}. Detection: threshold "
        f"{det.get('threshold_sigma')}σ on an image convolved with {det.get('kernel_source')} "
        f"(FWHM {det.get('kernel_fwhm_px')} px), at least {det.get('n_pixels')} connected pixels. "
        f"SNR estimator: {rr.get('catalog', {}).get('snr_estimator')}. Anomaly ranking: {rr.get('anomaly', {}).get('method', 'ensemble')}.")
    d.p("Anomaly rank is a percentile among the sources in this image (100 = most unusual by the features used). "
        "It is a ranking for review priority, not a probability that anything is new.")
    d.h("Results")
    d.kv({"sources detected": rr.get("n_sources"), "candidates selected": rr.get("n_candidates"),
          "median background RMS": result.background.median_rms})
    d.image(out / "overview.png", "Background-subtracted image, sources (blue), candidates (red, numbered), masked pixels (orange).")
    d.h("Candidates")
    if len(cands):
        cols = [c for c in KEY_COLUMNS + ["review_status", "artefact_evidence", "inspection_codes"] if c in cands]
        show = cands[cols].copy()
        show.insert(0, "#", np.arange(1, len(show) + 1))
        d.table(show)
        for i, (p, ins) in enumerate(zip(cut_paths, inspections)):
            d.image(p, f"Candidate #{i + 1}: {ins.status.value}; artefact evidence {ins.artefact_evidence}; "
                       + "; ".join(e.message for e in ins.evidence if e.severity != "INFO"))
    else:
        d.p("No candidates were selected.")
    d.h("Limitations")
    for text in ("Detection completeness and photometric accuracy for this image are not known until an "
                 "injection-recovery test is run ('achird inject').",
                 "Catalogue cross-matching has not been performed in this report ('achird crossmatch').",
                 "Artefact inspection covers the listed checks only; 'no flagged concerns' is not validation."):
        d.p("• " + text)
    return d


def jsonable_report(report: dict) -> dict:
    return json_safe({k: v for k, v in report.items() if not isinstance(v, (pd.DataFrame, np.ndarray))})
