"""ACHIRD command-line interface.

Run ``achird --help`` or ``achird <command> --help``. Every command writes
only into the output folder you give it; input files are never modified.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

from achird.version import __version__

logger = logging.getLogger("achird")


# What `achird --help` shows, by purpose. Every command has to be in here once.
GROUPS = (
    ("Find and download data", ("search", "products", "download", "verify")),
    ("Look at a file", ("inspect", "metadata", "validate", "observatories")),
    ("Images", ("analyze", "discover", "inject", "inspect-candidate", "crossmatch", "compare")),
    ("Light curves and spectra", ("timeseries", "spectrum")),
    ("Candidates from every tool", ("candidates",)),
    ("Try it and check it", ("demo", "generate-demo", "doctor")),
)


def _overview(about: dict[str, str]) -> str:
    """The commands by purpose, for the end of the help text."""
    from achird.tools import TOOLS

    groups = [(title, {n: about[n] for n in names}) for title, names in GROUPS]
    groups.insert(-2, ("Sub tools, with commands of their own", {n: f"{t.name}: {t.about}" for n, t in TOOLS.items()}))
    lines = [line for title, rows in groups for line in (f"{title}:", *(f"  {n:<19}{text}" for n, text in rows.items()), "")]
    return "\n".join([*lines, "achird COMMAND --help explains one command."])


def _print(obj) -> None:
    from achird.core.jsonutil import json_safe

    print(json.dumps(json_safe(obj), indent=2, ensure_ascii=False))


def _config(args):
    from achird.core.config import analysis_config, load_config_file

    data = load_config_file(args.config) if getattr(args, "config", None) else {}
    for key in ("threshold_sigma", "dq_policy", "kernel_fwhm_px", "n_pixels"):
        val = getattr(args, key, None)
        if val is not None:
            data[key] = val
    return analysis_config(data)


# ---------------------------------------------------------------- commands
def cmd_doctor(args):
    from achird.workflows import doctor

    rep = doctor()
    _print(rep)
    return 0 if rep["status"] == "OK" else 1


def cmd_observatories(args):
    from achird.acquisition.archives import archive_status
    from achird.adapters.base import list_adapters

    rows = [a.describe() for a in list_adapters()]
    if args.json:
        _print({"adapters": rows, "archives": archive_status().to_dict(orient="records")})
        return 0
    print(f"{'adapter':<14}{'status':<24}{'observatory':<40}products")
    for r in rows:
        prod = r["supported_products"]
        prod = prod if isinstance(prod, str) else ", ".join(prod)
        print(f"{r['name']:<14}{r['status']:<24}{r['observatory'][:39]:<40}{prod[:80]}")
    print("\nArchives:")
    for r in archive_status().itertuples():
        print(f"  {r.key:<9}{r.status:<14}{r.name} - {r.note}")
    print("\nSee docs/observatories.md for limitations of each adapter.")
    return 0


def cmd_generate_demo(args):
    from achird.synthetic import make_demo_dataset

    paths = make_demo_dataset(args.out)
    _print({k: str(v) for k, v in paths.items()})
    print("\nThese files are SYNTHETIC. They are for learning and testing, not science.", file=sys.stderr)
    return 0


def cmd_demo(args):
    from achird.workflows import run_demo

    steps = run_demo(args.out)
    _print(steps)
    print(f"\nOpen {Path(args.out) / 'analysis_epoch1' / 'report.html'} in a browser to see the report.", file=sys.stderr)
    return 0


def cmd_inspect(args):
    from achird.adapters.base import detect_adapter, open_dataset

    adapter, score = detect_adapter(args.file) if not args.adapter else (None, None)
    ds = open_dataset(args.file, adapter=args.adapter)
    out = {"adapter": args.adapter or adapter.name, "identify_score": score, "type": type(ds).__name__,
           "summary": ds.summary()}
    if args.provenance and hasattr(ds, "provenance"):
        from dataclasses import asdict

        out["provenance"] = asdict(ds.provenance)
    _print(out)
    return 0


def cmd_validate(args):
    from achird.adapters.base import open_dataset
    from achird.models.observation import Observation, validate_observation

    ds = open_dataset(args.file, adapter=args.adapter)
    issues = []
    if isinstance(ds, Observation):
        seen = set()
        for issue in list(ds.issues) + validate_observation(ds):   # adapters may already include the generic checks
            key = (issue.severity, issue.code, issue.message)
            if key not in seen:
                seen.add(key)
                issues.append(dict(issue.__dict__))
    errors = [i for i in issues if i["severity"] == "ERROR"]
    warnings = [i for i in issues if i["severity"] == "WARNING"]
    _print({"file": args.file, "type": type(ds).__name__, "data_kind": ds.data_kind.value,
            "data_kind_note": getattr(ds, "data_kind_note", "") or ds.metadata.get("data_kind_note", ""),
            "issues": issues,
            "status": "INVALID" if errors else "VALID_WITH_WARNINGS" if warnings else "VALID"})
    return 1 if errors else 0


def cmd_analyze(args):
    from achird.pipeline import analyze

    result = analyze(args.file, _config(args), adapter=args.adapter)
    paths = result.write(args.out, cutouts=args.cutouts)
    _print({"sources": len(result.catalog), "candidates": len(result.candidates),
            "data_kind": result.observation.data_kind.value, "report": str(paths.get("report_html"))})
    return 0


def cmd_discover(args):
    from achird.workflows import discover

    catalogs = args.catalogs.split(",") if args.crossmatch else None
    _print(discover(args.file, args.out, db=args.db, config=_config(args), crossmatch_catalogs=catalogs,
                    inject=args.inject))
    return 0


def cmd_inject(args):
    from achird.adapters.base import open_dataset
    from achird.pipeline import analyze
    from achird.reporting.reports import write_injection_report
    from achird.validation.injection import InjectionConfig, run_injection_recovery

    obs = open_dataset(args.file, adapter=args.adapter)
    cfg = _config(args)
    base = analyze(obs, cfg)
    icfg = InjectionConfig(n_per_trial=args.n, n_trials=args.trials, seed=args.seed, snr_min=args.snr_min,
                           snr_max=args.snr_max, add_poisson=args.poisson)
    if args.psf:
        from astropy.io import fits

        icfg.psf_image = fits.getdata(args.psf)
    rep = run_injection_recovery(obs, icfg, cfg, baseline=base)
    paths = write_injection_report(rep, args.out)
    _print({"overall": rep["overall"], "flux_at_50pct_completeness": rep["flux_at_50pct_completeness"],
            "report": str(paths["report_html"])})
    return 0


def cmd_inspect_candidate(args):
    from achird.pipeline import analyze
    from achird.validation.inspection import inspect_position

    r = analyze(args.file, _config(args), adapter=args.adapter)
    row = None
    if len(r.catalog):
        d = (r.catalog["x_centroid"] - args.x) ** 2 + (r.catalog["y_centroid"] - args.y) ** 2
        if d.min() <= 9:
            row = r.catalog.loc[d.idxmin()].to_dict()
    ins = inspect_position(r.observation, args.x, args.y, image=r.image,
                           psf_fwhm_px=r.run_record.get("psf_fwhm_px_used"), rms=r.background.median_rms, row=row)
    _print(ins.to_dict())
    return 0


def cmd_crossmatch(args):
    import pandas as pd

    from achird.crossmatch import MatchSettings, crossmatch, local_catalog
    from achird.reporting.reports import write_crossmatch_report

    cands = pd.read_csv(args.candidates)
    catalogs: list = [c for c in args.catalogs.split(",") if c]
    local = {}
    for item in args.local or []:
        key, _, path = item.partition("=")
        spec = local_catalog(key)
        catalogs.append(spec)
        local[key] = pd.read_csv(path) if path.endswith(".csv") else __import__("astropy.table").table.Table.read(path)
    xm = crossmatch(cands, catalogs, obs_epoch=args.epoch, local_tables=local,
                    settings=MatchSettings(n_sigma=args.n_sigma, max_radius_arcsec=args.max_radius),
                    field_radius_arcsec=args.field_radius, refresh=args.refresh)
    paths = write_crossmatch_report(xm, args.out)
    _print({"status_counts": xm["summary"].groupby(["catalog", "status"]).size().to_dict() if len(xm["summary"]) else {},
            "report": str(paths["report_html"]), "interpretation": xm["interpretation"]})
    return 0


def cmd_compare(args):
    from achird.multiwavelength.compare import associate, compare_epochs
    from achird.pipeline import analyze

    cfg = _config(args)
    results = [analyze(f, cfg) for f in args.files]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if args.mode == "epochs":
        if len(results) != 2:
            print("epochs mode needs exactly two files", file=sys.stderr)
            return 2
        df = compare_epochs(results[0], results[1], n_sigma=args.n_sigma, allow_mixed=args.allow_mixed)
        df.to_csv(out / "epoch_comparison.csv", index=False)
        _print({"counts": df["change_class"].value_counts().to_dict(), "note": df.attrs.get("note"),
                "table": str(out / "epoch_comparison.csv")})
    else:
        df = associate(results)
        df.to_csv(out / "association.csv", index=False)
        _print({"sources": len(df), "detected_in": df["detected_in"].value_counts().to_dict(),
                "bands": df.attrs.get("bands"), "table": str(out / "association.csv")})
    return 0


def cmd_timeseries(args):
    from achird.adapters.base import open_dataset
    from achird.reporting.reports import write_timeseries_report
    from achird.time_domain.analysis import TimeSeriesConfig, analyze_lightcurve, read_csv_lightcurve

    lc = (read_csv_lightcurve(args.file, args.time_col, args.flux_col, args.err_col)
          if args.file.lower().endswith(".csv") else open_dataset(args.file, adapter=args.adapter))
    ts = analyze_lightcurve(lc, TimeSeriesConfig(detrend_window_d=args.window, min_period_d=args.min_period,
                                                 max_period_d=args.max_period, event_sigma=args.event_sigma))
    paths = write_timeseries_report(ts, args.out)
    _print({"lomb_scargle": {k: ts["lomb_scargle"][k] for k in ("best_period_d", "power", "false_alarm_probability")},
            "bls": {k: ts["bls"].get(k) for k in ("period_d", "depth", "depth_snr", "duration_h")},
            "events": len(ts["events"]), "report": str(paths["report_html"])})
    return 0


def cmd_spectrum(args):
    from achird.adapters.base import open_dataset
    from achird.models.spectrum import SpectralCube, Spectrum1D
    from achird.reporting.reports import write_cube_report, write_spectrum_report
    from achird.spectroscopy.analysis import SpectrumConfig, analyze_spectrum, cube_moments

    ds = open_dataset(args.file, adapter=args.adapter)
    if isinstance(ds, SpectralCube):
        mom = cube_moments(ds, n_sigma=args.n_sigma)
        paths = write_cube_report(mom, args.out)
        _print({"type": "cube", "velocity_range_kms": mom["velocity_range_kms"], "report": str(paths["report_html"])})
    elif isinstance(ds, Spectrum1D):
        sp = analyze_spectrum(ds, SpectrumConfig(n_sigma=args.n_sigma, redshift=args.redshift))
        paths = write_spectrum_report(sp, args.out)
        _print({"type": "spectrum", "lines": [{k: ln.get(k) for k in ("type", "centre", "fwhm", "peak_snr")} |
                                              {"identifications": [i["line"] for i in ln["identifications"]]} for ln in sp["lines"]],
                "report": str(paths["report_html"])})
    else:
        print(f"{type(ds).__name__} is not a spectrum or cube.", file=sys.stderr)
        return 2
    return 0


def cmd_search(args):
    from achird.acquisition.archives import mast_search, obscore_search

    if args.archive == "mast":
        df = mast_search(args.ra, args.dec, args.radius, missions=args.missions.split(","),
                         product_type=args.product_type or None)
    else:
        df = obscore_search(args.archive, args.ra, args.dec, args.radius / 60.0, dataproduct_type=args.product_type or None)
    if args.out:
        df.to_csv(args.out, index=False)
    print(df.head(args.show).to_string())
    print(f"\n{len(df)} rows. Nothing was downloaded.", file=sys.stderr)
    return 0


def cmd_products(args):
    from achird.acquisition.archives import mast_products

    df = mast_products(args.obsid)
    if args.out:
        df.to_csv(args.out, index=False)
    print(df.to_string())
    return 0


def cmd_download(args):
    import pandas as pd

    from achird.acquisition.downloader import download

    rows = []
    if args.url:
        rows.append({"download_url": args.url, "productFilename": args.filename, "dataURI": args.url, "size": None})
    if args.products:
        rows += pd.read_csv(args.products).to_dict(orient="records")
    if len(rows) > args.max_files and not args.yes:
        print(f"{len(rows)} files selected (> --max-files {args.max_files}). Re-run with --yes to confirm.", file=sys.stderr)
        return 2
    done = []
    for r in rows:
        if r.get("public") is False:
            print(f"Skipping non-public product {r.get('productFilename')} (no access bypass).", file=sys.stderr)
            continue
        size = r.get("size")
        rec = download(r["download_url"], args.dest, archive=args.archive, archive_id=str(r.get("dataURI")),
                       filename=r.get("productFilename") or None,
                       expected_size=int(size) if size and size == size else None)
        done.append(rec.path)
    _print({"downloaded": done})
    return 0


def cmd_verify(args):
    from achird.acquisition.downloader import verify_download

    reps = [verify_download(f) for f in args.files]
    _print(reps)
    return 0 if all(r["status"] == "VERIFIED" for r in reps) else 1


def cmd_candidates(args):
    from achird.candidates import CandidateStore

    logging.getLogger("achird").info("Candidate database: %s", args.db)
    store = CandidateStore(args.db)
    sub = args.cand_cmd
    if sub == "list":
        df = store.list(status=args.status.split(",") if args.status else None)
        cols = ["candidate_id", "designation", "status", "scientific_class", "data_kind", "observatory", "anomaly_rank", "snr", "selection_reason"]
        text = {"anomaly_rank": lambda v: f"{v:.2f}", "snr": lambda v: f"{v:.1f}"}
        show = df[cols].apply(lambda c: c.map(lambda v: "-" if v is None or v != v else text.get(c.name, str)(v)))
        print(show.to_string(index=False) if len(df) else "(no candidates)")
    elif sub == "add":
        from achird.candidates import from_table

        finds = from_table(args.table, args.reason, args.where, ra=args.ra_col, dec=args.dec_col, snr=args.snr_col,
                           observatory=args.observatory, instrument=args.instrument, filter=args.filter)
        if len(finds) > args.max_rows and not args.yes:
            print(f"{len(finds)} rows selected (> --max-rows {args.max_rows}). Candidates cannot be deleted. Select fewer rows "
                  "with --where, or confirm with --yes.", file=sys.stderr)
            return 2
        done = store.add(finds, f"hand from {Path(args.table).name}", f"table:{finds[0].source_sha256}") if finds else []
        print(f"{len(done)} rows selected, {sum(new for _, new in done)} new candidates in {args.db}")
    elif sub == "show":
        _print(store.get(args.id))
    elif sub == "history":
        print(store.history(args.id).to_string(index=False))
    elif sub == "evidence":
        payload = json.loads(Path(args.payload).read_text()) if args.payload else None
        _print({"evidence_id": store.add_evidence(args.id, args.kind, args.summary, payload, args.actor)})
    elif sub == "set-status":
        store.transition(args.id, args.status, args.reason, args.actor, [int(i) for i in args.evidence or []])
        print(f"{args.id}: {store.get(args.id)['status']}")
    elif sub == "classify":
        store.classify(args.id, args.cls, args.justification, args.actor, [int(i) for i in args.evidence or []])
        print(f"{args.id}: {store.get(args.id)['scientific_class']}")
    elif sub == "note":
        store.add_note(args.id, args.text, args.author)
        print("note added")
    elif sub == "export":
        print(store.export(args.path))
    elif sub == "dossier":
        from achird.reporting.reports import write_dossier

        _print({k: str(v) for k, v in write_dossier(store, args.id, args.out).items()})
    elif sub == "report":
        from achird.reporting.reports import write_candidate_catalogue_report

        _print({k: str(v) for k, v in write_candidate_catalogue_report(store, args.out).items()})
    return 0


# ---------------------------------------------------------------- parser
def build_parser() -> argparse.ArgumentParser:
    from achird.candidates.store import default_db

    # Global options are accepted before or after the command name.
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("-v", "--verbose", action="count", default=argparse.SUPPRESS, help="more log output (-v, -vv)")
    common.add_argument("-q", "--quiet", action="store_true", default=argparse.SUPPRESS, help="only warnings and errors")
    common.add_argument("--log-file", default=argparse.SUPPRESS, help="also write the log to this file")
    p = argparse.ArgumentParser(prog="achird", parents=[common], formatter_class=argparse.RawDescriptionHelpFormatter,
                                description="ACHIRD - Archive Candidate Hunting, Inspection, Ranking and Detection")
    # No p.set_defaults() for these: the action objects are shared with every
    # subparser, so a default here would overwrite a flag given before the command.
    p.add_argument("--version", action="version", version=f"achird {__version__}")
    sp = p.add_subparsers(dest="command", metavar="COMMAND", help="one of the commands below")
    about = {}

    def add(name, func, help_):
        about[name] = help_
        s = sp.add_parser(name, description=help_, parents=[common])
        s.set_defaults(func=func)
        return s

    def analysis_opts(s):
        s.add_argument("--config", help="JSON/YAML analysis settings")
        s.add_argument("--threshold", dest="threshold_sigma", type=float, help="detection threshold in sigma (default 3)")
        s.add_argument("--dq-policy", dest="dq_policy", choices=["DEFAULT", "EXCLUDE_NONZERO", "INCLUDE_ALL"])
        s.add_argument("--kernel-fwhm", dest="kernel_fwhm_px", type=float, help="force the detection kernel FWHM [px]")
        s.add_argument("--adapter", help="force an adapter (see 'achird observatories')")

    add("doctor", cmd_doctor, "check the installation (no network access)")
    s = add("observatories", cmd_observatories, "list supported observatories, products and status")
    s.add_argument("--json", action="store_true")
    s = add("generate-demo", cmd_generate_demo, "write the synthetic demonstration data set")
    s.add_argument("out", nargs="?", default="achird_demo_data")
    s = add("demo", cmd_demo, "run every module on synthetic data (offline)")
    s.add_argument("--out", default="achird_demo")
    s = add("inspect", cmd_inspect, "show what ACHIRD reads from a file (metadata)")
    s.add_argument("file")
    s.add_argument("--adapter")
    s.add_argument("--provenance", action="store_true")
    s = add("metadata", cmd_inspect, "alias of 'inspect'")
    s.add_argument("file")
    s.add_argument("--adapter")
    s.add_argument("--provenance", action="store_true")
    s = add("validate", cmd_validate, "check a file for problems before analysis")
    s.add_argument("file")
    s.add_argument("--adapter")
    s = add("analyze", cmd_analyze, "detect sources, rank anomalies, write reports")
    s.add_argument("file")
    s.add_argument("--out", required=True)
    s.add_argument("--cutouts", type=int, default=25)
    analysis_opts(s)
    s = add("discover", cmd_discover, "analyse + inspect + register candidates (+ optional cross-match / injection)")
    s.add_argument("file")
    s.add_argument("--out", required=True)
    s.add_argument("--db", default="default", help="candidate database; by default the one that all ACHIRD tools share, "
                   "and for simulated data one in the output folder")
    s.add_argument("--crossmatch", action="store_true", help="query catalogues (network)")
    s.add_argument("--catalogs", default="gaia_dr3,simbad")
    s.add_argument("--inject", action="store_true", help="also run injection-recovery")
    analysis_opts(s)
    s = add("inject", cmd_inject, "injection-recovery completeness test")
    s.add_argument("file")
    s.add_argument("--out", required=True)
    s.add_argument("--n", type=int, default=40, help="sources per trial")
    s.add_argument("--trials", type=int, default=3)
    s.add_argument("--seed", type=int, default=1234)
    s.add_argument("--snr-min", type=float, default=2.0)
    s.add_argument("--snr-max", type=float, default=50.0)
    s.add_argument("--psf", help="PSF image FITS (e.g. from STPSF); default Gaussian at measured FWHM")
    s.add_argument("--poisson", action="store_true", help="add shot noise (count units only)")
    analysis_opts(s)
    s = add("inspect-candidate", cmd_inspect_candidate, "artefact checks at one pixel position")
    s.add_argument("file")
    s.add_argument("--x", type=float, required=True)
    s.add_argument("--y", type=float, required=True)
    analysis_opts(s)
    s = add("crossmatch", cmd_crossmatch, "match a candidates CSV (ra, dec, pos_err_arcsec) to catalogues")
    s.add_argument("candidates")
    s.add_argument("--out", required=True)
    s.add_argument("--catalogs", default="gaia_dr3,simbad,ps1,2mass,allwise")
    s.add_argument("--local", action="append", metavar="KEY=PATH", help="offline catalogue table (csv/ecsv/fits)")
    s.add_argument("--epoch", type=float, help="observation epoch (decimal year) for proper motion")
    s.add_argument("--n-sigma", type=float, default=3.0)
    s.add_argument("--max-radius", type=float, default=10.0)
    s.add_argument("--field-radius", type=float, default=60.0)
    s.add_argument("--refresh", action="store_true", help="ignore the query cache")
    s = add("compare", cmd_compare, "compare epochs or associate bands")
    s.add_argument("files", nargs="+")
    s.add_argument("--out", required=True)
    s.add_argument("--mode", choices=["epochs", "bands"], default="epochs")
    s.add_argument("--n-sigma", type=float, default=5.0)
    s.add_argument("--allow-mixed", action="store_true")
    analysis_opts(s)
    s = add("timeseries", cmd_timeseries, "light-curve analysis (FITS light curve or CSV)")
    s.add_argument("file")
    s.add_argument("--out", required=True)
    s.add_argument("--adapter")
    s.add_argument("--time-col", default="time")
    s.add_argument("--flux-col", default="flux")
    s.add_argument("--err-col", default="flux_err")
    s.add_argument("--window", type=float, default=1.0, help="detrending window [d]")
    s.add_argument("--min-period", type=float)
    s.add_argument("--max-period", type=float)
    s.add_argument("--event-sigma", type=float, default=4.0)
    s = add("spectrum", cmd_spectrum, "1-D spectrum lines or cube moments")
    s.add_argument("file")
    s.add_argument("--out", required=True)
    s.add_argument("--adapter")
    s.add_argument("--n-sigma", type=float, default=5.0)
    s.add_argument("--redshift", type=float, default=0.0)
    s = add("search", cmd_search, "search an archive (network)")
    s.add_argument("--ra", type=float, required=True)
    s.add_argument("--dec", type=float, required=True)
    s.add_argument("--radius", type=float, default=2.0, help="arcmin")
    s.add_argument("--archive", default="mast", choices=["mast", "eso", "alma", "cadc", "irsa", "heasarc", "euclid"])
    s.add_argument("--missions", default="JWST,HST")
    s.add_argument("--product-type", default="image")
    s.add_argument("--out", help="save results as CSV")
    s.add_argument("--show", type=int, default=30)
    s = add("products", cmd_products, "list downloadable MAST products for observation IDs (network)")
    s.add_argument("obsid", nargs="+")
    s.add_argument("--out")
    s = add("download", cmd_download, "download products with checksum and provenance (network)")
    s.add_argument("--url")
    s.add_argument("--filename")
    s.add_argument("--products", help="CSV from 'achird products --out'")
    s.add_argument("--dest", default="data/raw")
    s.add_argument("--archive", default="MAST")
    s.add_argument("--max-files", type=int, default=10)
    s.add_argument("--yes", action="store_true", help="confirm downloading more than --max-files")
    s = add("verify", cmd_verify, "re-check downloaded files against their acquisition records")
    s.add_argument("files", nargs="+")

    c = add("candidates", cmd_candidates, "manage the persistent candidate catalogue")
    c.add_argument("--db", default=default_db(), help="by default the one that all ACHIRD tools share: %(default)s")
    cs = c.add_subparsers(dest="cand_cmd", required=True)
    _cs_add = cs.add_parser

    def cs_add(name, **kw):
        return _cs_add(name, parents=[common], **kw)

    cs.add_parser = cs_add  # type: ignore[method-assign]
    x = cs.add_parser("list")
    x.add_argument("--status")
    x = cs.add_parser("add", description="Add rows of a table (CSV, ECSV, FITS or VOTable) that you selected yourself.")
    x.add_argument("table")
    x.add_argument("--reason", required=True, help="why these rows are unusual")
    x.add_argument("--where", help="which rows, for example: \"alpha < -1.3\"")
    x.add_argument("--observatory", default="")
    x.add_argument("--instrument", default="")
    x.add_argument("--filter", default="")
    x.add_argument("--ra-col", default="ra", help="column with the right ascension in degrees")
    x.add_argument("--dec-col", default="dec", help="column with the declination in degrees")
    x.add_argument("--snr-col", default="snr")
    x.add_argument("--max-rows", type=int, default=100)
    x.add_argument("--yes", action="store_true", help="confirm adding more than --max-rows")
    for name in ("show", "history"):
        cs.add_parser(name).add_argument("id")
    x = cs.add_parser("evidence")
    x.add_argument("id")
    x.add_argument("--kind", required=True)
    x.add_argument("--summary", required=True)
    x.add_argument("--payload", help="JSON file")
    x.add_argument("--actor", required=True, help="your name, or 'software'")
    x = cs.add_parser("set-status")
    x.add_argument("id")
    x.add_argument("status")
    x.add_argument("--reason", required=True)
    x.add_argument("--actor", required=True)
    x.add_argument("--evidence", nargs="*")
    x = cs.add_parser("classify")
    x.add_argument("id")
    x.add_argument("cls")
    x.add_argument("--justification", required=True)
    x.add_argument("--actor", required=True)
    x.add_argument("--evidence", nargs="*")
    x = cs.add_parser("note")
    x.add_argument("id")
    x.add_argument("text")
    x.add_argument("--author", required=True)
    x = cs.add_parser("export")
    x.add_argument("path", help=".csv .json .ecsv or .fits")
    x = cs.add_parser("dossier")
    x.add_argument("id")
    x.add_argument("--out", required=True)
    x = cs.add_parser("report")
    x.add_argument("--out", required=True)
    p.epilog = _overview(about)
    return p


def main(argv: list[str] | None = None) -> int:
    from achird.core.config import setup_logging
    from achird.core.errors import AchirdError
    from achird.tools import TOOLS
    from achird.tools import run as run_tool

    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] in TOOLS:
        return run_tool(argv[0], argv[1:])
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "func", None):
        parser.print_help()
        return 0
    for name, default in (("verbose", 0), ("quiet", False), ("log_file", None)):
        if not hasattr(args, name):
            setattr(args, name, default)
    setup_logging(-1 if args.quiet else args.verbose, args.log_file)
    import warnings

    if not args.verbose:
        warnings.filterwarnings("ignore", category=UserWarning, module="astropy")
        from astropy.utils.exceptions import AstropyWarning

        warnings.filterwarnings("ignore", category=AstropyWarning)
    try:
        return int(args.func(args) or 0)
    except AchirdError as exc:
        print(f"ERROR ({type(exc).__name__}): {exc}", file=sys.stderr)
        return 2
    except FileNotFoundError as exc:
        print(f"ERROR: file not found: {exc.filename or exc}", file=sys.stderr)
        return 2
    except BrokenPipeError:  # output piped into e.g. 'head'
        import os

        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        return 0
    except KeyboardInterrupt:
        print("Interrupted.", file=sys.stderr)
        return 130
    except OSError as exc:  # includes requests/urllib3 connection errors
        if args.verbose:
            raise
        name = type(exc).__name__
        print(f"ERROR ({name}): {str(exc)[:400]}\n"
              "If this is a network problem: check your internet connection, proxy or firewall, and the archive's "
              "status page; then retry. Run with -v for the full traceback.", file=sys.stderr)
        return 3


if __name__ == "__main__":
    sys.exit(main())
