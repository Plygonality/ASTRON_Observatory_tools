"""End-to-end workflows used by the CLI: environment check, discovery run, offline demo."""

from __future__ import annotations

import importlib
import logging
import platform
import sys
import tempfile
from pathlib import Path
from typing import Any

import pandas as pd

from achird.core.provenance import package_version, utc_now, write_json
from achird.core.vocabulary import DataKind
from achird.version import __version__

logger = logging.getLogger(__name__)

CORE = ["numpy", "scipy", "astropy", "photutils", "pandas", "sklearn", "matplotlib"]
OPTIONAL = {"astroquery": "archives", "requests": "archives", "pyvo": "archives", "roman_datamodels": "roman",
            "asdf": "roman", "gwcs": "roman", "stdatamodels": "jwst", "reproject": "align", "yaml": "core"}


def doctor() -> dict[str, Any]:
    """Report Python, packages and write permissions. Makes no network requests."""
    def ver(mod):
        try:
            m = importlib.import_module(mod)
            return getattr(m, "__version__", None) or package_version(mod) or "installed"
        except Exception:  # noqa: BLE001 - absence is the information
            return None

    core = {m: ver(m) for m in CORE}
    opt = {m: {"version": ver(m), "extra": e} for m, e in OPTIONAL.items()}
    problems = [f"Missing core package {m}" for m, v in core.items() if v is None]
    if sys.version_info < (3, 11):  # noqa: UP036 - doctor reports this explicitly
        problems.append(f"Python {platform.python_version()} is too old; ACHIRD needs 3.11 or newer.")
    try:
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / "probe").write_text("ok")
        writable = True
    except OSError:
        writable = False
        problems.append("Temporary directory is not writable.")
    from achird import tools
    from achird.adapters.base import list_adapters

    return {"achird": __version__, "python": platform.python_version(), "platform": platform.platform(),
            "executable": sys.executable, "core_packages": core, "optional_packages": opt,
            "sub_tools": tools.status(), "adapters": [a.name for a in list_adapters()], "temp_writable": writable,
            "status": "OK" if not problems else "PROBLEMS", "problems": problems, "utc": utc_now()}


def discover(path: str | Path, out: str | Path, *, db: str | Path | None = None, config=None,
             crossmatch_catalogs=None, fetcher=None, inject: bool = False) -> dict[str, Any]:
    """Analyse → inspect → register candidates → (optional) cross-match → reports.

    ``db`` is the candidate database, or ``"default"`` for the one that all ACHIRD tools share. With ``"default"``,
    candidates in simulated data go in a database in ``out`` instead. Without ``db`` nothing is registered.
    """
    from achird.candidates import CandidateStore, record_crossmatch, record_inspection, run_db
    from achird.pipeline import analyze
    from achird.validation.inspection import inspect_candidates

    out = Path(out)
    result = analyze(path, config)
    paths = result.write(out)
    summary: dict[str, Any] = {"outputs": {k: str(v) for k, v in paths.items()}, "n_sources": len(result.catalog),
                               "n_candidates": len(result.candidates), "data_kind": result.observation.data_kind.value}
    ids: list[str] = []
    if db == "default":
        db = run_db(out, result.observation.data_kind in (DataKind.SYNTHETIC, DataKind.SIMULATION))
    if db:
        store = CandidateStore(db)
        ids = store.add_from_analysis(result)
        for cid, ins in zip(ids, inspect_candidates(result)):
            record_inspection(store, cid, ins)
        summary["candidate_ids"] = ids
        summary["database"] = str(db)
    if crossmatch_catalogs and len(result.candidates):
        from achird.crossmatch import crossmatch
        from achird.reporting.reports import write_crossmatch_report

        epoch = _decimal_year(result.observation.observation_date)
        cands = result.candidates.reset_index(drop=True)
        xm = crossmatch(cands, crossmatch_catalogs, obs_epoch=epoch, fetcher=fetcher)
        write_crossmatch_report(xm, out / "crossmatch")
        summary["crossmatch_status_counts"] = xm["summary"].groupby(["catalog", "status"]).size().to_dict()
        if db:
            for i, cid in enumerate(ids):
                record_crossmatch(store, cid, xm["summary"][xm["summary"]["candidate_index"] == i], xm["settings"])
    if inject:
        from achird.reporting.reports import write_injection_report
        from achird.validation.injection import run_injection_recovery

        rep = run_injection_recovery(result.observation, baseline=result)
        write_injection_report(rep, out / "validation")
        summary["completeness_overall"] = rep["overall"]
    write_json(out / "discover_summary.json", {k: (str(v) if isinstance(v, tuple) else v) for k, v in summary.items()})
    return summary


def _decimal_year(date: str | None) -> float | None:
    if not date:
        return None
    try:
        from astropy.time import Time

        return float(Time(date).decimalyear)
    except Exception:  # noqa: BLE001 - unknown epoch is handled downstream
        return None


def run_demo(out: str | Path) -> dict[str, Any]:
    """Complete offline demonstration on synthetic data. No network access."""
    from achird.adapters.base import open_dataset
    from achird.candidates import CandidateStore, record_inspection
    from achird.multiwavelength.compare import associate, compare_epochs
    from achird.pipeline import analyze
    from achird.reporting.reports import (
        write_candidate_catalogue_report,
        write_cube_report,
        write_dossier,
        write_injection_report,
        write_spectrum_report,
        write_timeseries_report,
    )
    from achird.spectroscopy.analysis import analyze_spectrum, cube_moments
    from achird.synthetic import make_demo_dataset
    from achird.time_domain.analysis import analyze_lightcurve
    from achird.validation.injection import InjectionConfig, run_injection_recovery
    from achird.validation.inspection import inspect_candidates
    from achird.validation.matching import match_positions

    out = Path(out)
    data = out / "data"
    files = make_demo_dataset(data)
    steps: dict[str, Any] = {"note": "All inputs are SYNTHETIC. Nothing here is an astronomical result."}
    r1 = analyze(files["image_epoch1"])
    r1.write(out / "analysis_epoch1")
    truth = pd.read_csv(Path(files["image_epoch1"]).with_name(Path(files["image_epoch1"]).stem + "_truth.csv"))
    m = match_positions(truth[["x", "y"]].to_numpy(), r1.catalog[["x_centroid", "y_centroid"]].to_numpy(), 5.0)
    truth["detected"] = False
    truth.loc[m.truth_index, "detected"] = True
    steps["detection_vs_truth_note"] = "fraction of planted objects with a detection within 5 px"
    steps["detection_vs_truth"] = truth.groupby("kind")["detected"].mean().round(3).to_dict()
    rep = run_injection_recovery(r1.observation, InjectionConfig(n_per_trial=40, n_trials=2), baseline=r1)
    write_injection_report(rep, out / "validation")
    steps["injection_completeness"] = rep["overall"]
    steps["flux_at_50pct"] = rep["flux_at_50pct_completeness"]
    r2 = analyze(files["image_epoch2"])
    ch = compare_epochs(r1, r2)
    (out / "epochs").mkdir(parents=True, exist_ok=True)
    ch.to_csv(out / "epochs" / "epoch_comparison.csv", index=False)
    steps["epoch_changes"] = ch["change_class"].value_counts().to_dict()
    r3 = analyze(files["image_ir"])
    assoc = associate([r1, r3], ["optical", "infrared"])
    (out / "multiwavelength").mkdir(parents=True, exist_ok=True)
    assoc.to_csv(out / "multiwavelength" / "association.csv", index=False)
    steps["multiwavelength_detected_in"] = assoc["detected_in"].value_counts().to_dict()
    ts = analyze_lightcurve(open_dataset(files["lightcurve"]))
    write_timeseries_report(ts, out / "timeseries")
    steps["timeseries"] = {"ls_period_d": ts["lomb_scargle"]["best_period_d"], "bls_period_d": ts["bls"].get("period_d"),
                           "bls_depth": ts["bls"].get("depth"), "n_events": len(ts["events"]),
                           "n_events_off_ephemeris": sum(not e.get("on_bls_ephemeris") for e in ts["events"])}
    sp = analyze_spectrum(open_dataset(files["spectrum"]))
    write_spectrum_report(sp, out / "spectrum")
    steps["spectrum_lines"] = [(ln["type"], round(ln.get("centre", float("nan")), 2),
                                ln["identifications"][0]["line"] if ln["identifications"] else None) for ln in sp["lines"]]
    mom = cube_moments(open_dataset(files["cube"]))
    write_cube_report(mom, out / "cube")
    steps["cube_velocity_range_kms"] = mom["velocity_range_kms"]
    store = CandidateStore(out / "candidates.db")
    ids = store.add_from_analysis(r1)
    for cid, ins in zip(ids, inspect_candidates(r1)):
        record_inspection(store, cid, ins)
    write_candidate_catalogue_report(store, out / "catalogue")
    if ids:
        write_dossier(store, ids[0], out / "dossiers", r1)
    steps["candidates"] = store.list()["status"].value_counts().to_dict()
    write_json(out / "demo_summary.json", steps)
    return steps
