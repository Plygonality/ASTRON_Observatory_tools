"""Report builders for validation, time series, spectra, cubes, cross-matches and candidate dossiers."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from achird.core.jsonutil import json_safe
from achird.core.provenance import write_json
from achird.reporting import figures
from achird.reporting.document import Document


def _strip(report: dict) -> dict:
    return json_safe({k: v for k, v in report.items()
                      if not isinstance(v, (pd.DataFrame, np.ndarray)) and k != "celestial_wcs"})


def write_injection_report(report: dict, out: Path) -> dict[str, Path]:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = {"json": out / "injection_recovery.json", "table": out / "injections.csv"}
    write_json(paths["json"], _strip(report))
    report["table"].to_csv(paths["table"], index=False)
    paths["plot"] = figures.completeness_plot(report, out / "completeness.png")
    o = report["observation"]
    d = Document(f"ACHIRD injection-recovery: {o['file']}")
    if o["data_kind"] != "OBSERVATION":
        d.warn(f"Data kind {o['data_kind']}: completeness applies to this file only.")
    d.h("Settings")
    d.kv(report["settings"])
    d.h("Overall")
    ov = report["overall"]
    d.kv({"recovered / injected": f"{ov['recovered']} / {ov['eligible']}", "completeness": ov["completeness"],
          "Wilson 95%": ov["wilson_95"], "Clopper-Pearson 95%": ov["clopper_pearson_95"],
          "flux at 50% completeness": report.get("flux_at_50pct_completeness")})
    d.image(paths["plot"], "Completeness versus injected flux with Wilson 95% intervals.")
    d.h("Completeness by flux bin")
    d.table(pd.DataFrame(report["completeness_by_flux"]))
    d.h("Positional accuracy (recovered injections)")
    d.kv(report["positional_accuracy"] or {"status": "no recoveries"})
    d.h("Photometric accuracy")
    pa = report["photometric_accuracy"] or {}
    d.kv({k: json.dumps(v) if isinstance(v, dict) else v for k, v in pa.items()} or {"status": "no recoveries"})
    d.h("False positives")
    d.kv(report["false_positives"])
    d.h("Limitations")
    for text in report["limitations"]:
        d.p("• " + text)
    paths.update({f"report_{k}": v for k, v in d.write(out, "validation_report").items()})
    return paths


def write_timeseries_report(ts: dict, out: Path) -> dict[str, Path]:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = {"json": out / "timeseries.json", "lightcurve": out / "lightcurve_processed.csv",
             "periodogram": out / "periodogram.csv"}
    write_json(paths["json"], _strip(ts))
    ts["frame"].to_csv(paths["lightcurve"], index=False)
    ts["periodogram"].to_csv(paths["periodogram"], index=False)
    paths["plot"] = figures.lightcurve_plot(ts, out / "lightcurve.png")
    lc = ts["lightcurve"]
    d = Document(f"ACHIRD time-series analysis: {lc.get('target') or lc.get('file') or ''}")
    if lc.get("data_kind") != "OBSERVATION":
        d.warn(f"Data kind {lc.get('data_kind')}.")
    d.h("Light curve")
    d.kv({k: lc.get(k) for k in ("observatory", "target", "sector", "band", "n_cadences", "n_good", "time_format",
                                 "time_scale", "flux_unit", "flux_column", "data_kind")})
    d.kv(ts["cleaning"] | ts["normalisation"] | ts["detrending"])
    d.image(paths["plot"], "Top: normalised flux and trend (events shaded). Middle: Lomb-Scargle periodogram. Bottom: detrended flux folded on the BLS period.")
    d.h("Variability")
    d.kv(ts["variability"])
    d.h("Lomb-Scargle")
    ls = dict(ts["lomb_scargle"])
    d.table(pd.DataFrame(ls.pop("top_peaks")))
    d.kv(ls)
    d.h("Box least squares")
    d.kv(ts["bls"])
    d.h("Events")
    d.table(pd.DataFrame(ts["events"]))
    d.p(ts["interpretation"])
    paths.update({f"report_{k}": v for k, v in d.write(out, "timeseries_report").items()})
    return paths


def write_spectrum_report(sp: dict, out: Path) -> dict[str, Path]:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = {"json": out / "spectrum.json", "lines": out / "lines.csv", "spectrum": out / "spectrum_processed.csv"}
    write_json(paths["json"], _strip(sp))
    rows = []
    for ln in sp["lines"]:
        r = {k: v for k, v in ln.items() if k != "identifications"}
        r["identification_candidates"] = ", ".join(i["line"] for i in ln["identifications"])
        rows.append(r)
    lines = pd.DataFrame(rows)
    lines.to_csv(paths["lines"], index=False)
    sp["frame"].to_csv(paths["spectrum"], index=False)
    paths["plot"] = figures.spectrum_plot(sp, out / "spectrum.png")
    s = sp["spectrum"]
    d = Document(f"ACHIRD spectrum analysis: {s.get('target') or s.get('file') or ''}")
    if s.get("data_kind") != "OBSERVATION":
        d.warn(f"Data kind {s.get('data_kind')}.")
    d.kv({k: s.get(k) for k in ("observatory", "instrument", "target", "spectral_type", "spectral_unit", "flux_unit",
                                "n_channels", "data_kind")})
    d.kv(sp["continuum"] | {"noise": sp["noise_source"], "threshold [sigma]": sp["detection_threshold_sigma"]})
    d.image(paths["plot"], "Spectrum with continuum; dotted lines mark detected features.")
    d.h("Detected features")
    keep = [c for c in ("type", "centre", "centre_err", "fwhm", "peak_snr", "integrated_flux", "integrated_flux_err",
                        "equivalent_width", "identification_candidates", "fit_status") if c in lines]
    d.table(lines[keep] if len(lines) else lines)
    d.p(sp["identification_note"])
    d.p("Equivalent width convention: " + sp["equivalent_width_convention"])
    paths.update({f"report_{k}": v for k, v in d.write(out, "spectrum_report").items()})
    return paths


def write_cube_report(mom: dict, out: Path) -> dict[str, Path]:
    from astropy.io import fits

    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = {}
    for k in ("moment0", "moment1", "moment2"):
        paths[k] = out / f"{k}.fits"
        hdr = fits.Header()
        hdr["ASTKIND"] = mom["cube"].get("data_kind", "UNVERIFIED")
        hdr["COMMENT"] = f"ACHIRD {k}; mask: {mom['mask_rule']}".replace("×", "x").encode("ascii", "replace").decode()
        wcs = mom.get("celestial_wcs")
        if wcs is not None:
            hdr.update(wcs.to_header())
        fits.PrimaryHDU(np.asarray(mom[k], np.float32), hdr).writeto(paths[k], overwrite=True)
    write_json(out / "moments.json", _strip(mom))
    paths["plot"] = figures.moments_plot(mom, out / "moments.png")
    d = Document(f"ACHIRD cube moments: {mom['cube'].get('file') or ''}")
    d.kv({k: mom["cube"].get(k) for k in ("observatory", "instrument", "shape_spectral_y_x", "spectral_type",
                                          "brightness_unit", "data_kind")})
    d.kv({"mask": mom["mask_rule"], "velocity": mom["velocity"], "moment0 unit": mom["moment0_unit"],
          "pixels with signal": mom["n_pixels_with_signal"], "velocity range [km/s]": mom["velocity_range_kms"]})
    d.image(paths["plot"], "Moment 0 (integrated intensity), 1 (velocity), 2 (dispersion).")
    d.p(mom["note"])
    paths.update({f"report_{k}": v for k, v in d.write(out, "cube_report").items()})
    return paths


def write_crossmatch_report(xm: dict, out: Path) -> dict[str, Path]:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    paths = {"summary": out / "crossmatch_summary.csv", "counterparts": out / "crossmatch_counterparts.csv",
             "json": out / "crossmatch.json"}
    xm["summary"].to_csv(paths["summary"], index=False)
    xm["counterparts"].to_csv(paths["counterparts"], index=False)
    write_json(paths["json"], {"settings": xm["settings"], "queries": xm["queries"], "interpretation": xm["interpretation"]})
    d = Document("ACHIRD catalogue cross-match")
    d.p(xm["interpretation"])
    d.kv(xm["settings"])
    s = xm["summary"]
    if len(s):
        d.h("Status counts")
        d.table(s.pivot_table(index="catalog", columns="status", values="n_within", aggfunc="size", fill_value=0).reset_index())
        d.h("Per candidate")
        cols = [c for c in ("candidate_index", "catalog", "status", "coverage", "n_within", "match_id", "separation_arcsec",
                            "norm_sep", "radius_arcsec", "p_chance", "pm_status", "note") if c in s]
        d.table(s[cols], max_rows=200)
    d.h("Catalogue references")
    for cat, cit in s.drop_duplicates("catalog")[["catalog_name", "citation"]].itertuples(index=False) if len(s) and "citation" in s else []:
        d.p(f"• {cat}: {cit}")
    paths.update({f"report_{k}": v for k, v in d.write(out, "crossmatch_report").items()})
    return paths


def write_dossier(store, cid: str, out: Path, result=None) -> dict[str, Path]:
    """One candidate: identity, detections, evidence, workflow history, notes."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    c = store.get(cid)
    write_json(out / f"{cid}.json", c)
    d = Document(f"Candidate dossier {cid}")
    if c["data_kind"] != "OBSERVATION":
        d.warn(f"Source data kind: {c['data_kind']}.")
    d.kv({k: c.get(k) for k in ("candidate_id", "designation", "status", "scientific_class", "ra", "dec", "x", "y",
                                "source_file", "source_sha256", "observatory", "instrument", "filter", "data_kind",
                                "anomaly_rank", "snr", "flags", "selection_reason", "created_utc")})
    d.p("The designation is internal to this ACHIRD catalogue and is not an IAU-registered name.")
    if result is not None:
        rows = result.candidates
        sel = rows[(abs(rows["x_centroid"] - c["x"]) < 0.5) & (abs(rows["y_centroid"] - c["y"]) < 0.5)]
        if len(sel):
            p = figures.cutout(result, sel.iloc[0], out / f"{cid}_cutout.png", title=cid)
            d.image(p, "Cutout: background-subtracted science, DQ, per-pixel S/N.")
    d.h("Detections")
    d.table(pd.DataFrame(c["detections"]).drop(columns=["row_json"], errors="ignore"))
    d.h("Evidence")
    ev = pd.DataFrame(c["evidence"])
    d.table(ev.drop(columns=["payload"], errors="ignore") if len(ev) else ev)
    d.h("Workflow history")
    d.table(pd.DataFrame(c["transitions"]))
    d.h("Classifications")
    d.table(pd.DataFrame(c["classifications"]))
    d.h("Notes")
    d.table(pd.DataFrame(c["notes"]))
    return d.write(out, cid)


def write_candidate_catalogue_report(store, out: Path) -> dict[str, Path]:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    df = store.list()
    paths = {"csv": store.export(out / "candidates.csv")}
    if len(df):
        paths["ecsv"] = store.export(out / "candidates.ecsv")
        paths["fits"] = store.export(out / "candidates.fits")
    paths["json"] = store.export(out / "candidates.json")
    d = Document("ACHIRD candidate catalogue")
    d.kv({"database": str(store.path), "candidates": len(df)})
    if len(df):
        d.h("By status")
        d.table(df["status"].value_counts().rename_axis("status").reset_index())
        d.h("By scientific class")
        d.table(df["scientific_class"].value_counts().rename_axis("scientific_class").reset_index())
        d.h("Candidates")
        d.table(df[["candidate_id", "designation", "status", "scientific_class", "data_kind", "observatory", "anomaly_rank", "snr",
                    "selection_reason"]], max_rows=300)
    d.p("Rejected candidates are kept with their reasons; statuses are workflow states, not discoveries.")
    paths.update({f"report_{k}": v for k, v in d.write(out, "candidate_catalogue").items()})
    return paths


def to_jsonable(obj: Any) -> Any:
    return json_safe(obj)
