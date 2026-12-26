"""The commands of ``achird radio``, which also run as ``achird-radio``. Every subcommand is a thin layer over a public function, so scripts can do the same things."""

from __future__ import annotations

import argparse
import os
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from achird_radio import __version__
from achird_radio.core.errors import AchirdError


def _target(s: str) -> Any:
    """``150.1,2.2`` (degrees) or a name."""
    a, sep, b = s.partition(",")
    if sep:
        try:
            return float(a), float(b)
        except ValueError:
            pass
    return s


def _emit(t, out: str | None, columns: Sequence[str] | None = None) -> None:
    """Write a table to a file, or print it."""
    if out:
        t.write(out, overwrite=True)
        print(f"{len(t)} rows written to {out}")
    else:
        show = t[[c for c in columns if c in t.colnames]] if columns else t
        print("\n".join(show.pformat(max_lines=60, max_width=200)))
        print(f"{len(t)} rows")


def archives(a) -> int:
    from astropy.table import Table

    from achird_radio.data_access import registry, unified

    if a.check:
        t = unified.check(a.names or None)
        _emit(t, a.out)
        return 0 if all(t["ok"]) else 1
    rows = [(x.key, x.name, x.regime, "TAP" if x.tap else "portal", x.auth, x.evidence) for x in registry.ARCHIVES.values() if not a.names or x.key in a.names]
    _emit(Table(rows=rows, names=("archive", "name", "regime", "access", "login", "address")), a.out)
    return 0


def search(a) -> int:
    from achird_radio.data_access import unified

    band = tuple(float(x) * 1e6 for x in a.freq_mhz) if a.freq_mhz else None
    t = unified.search(_target(a.target), a.radius, a.archives, product=a.product, freq_range_hz=band, top=a.top)
    _emit(t, a.out, ("archive", "obs_id", "target", "instrument", "product_type", "freq_min_hz", "freq_max_hz", "rights"))
    for k, v in (t.meta.get("failed") or {}).items():
        print(f"{k}: {v}", file=sys.stderr)
    return 0


def catalog(a) -> int:
    from achird_radio.data_access import astron_vo, catalogs

    if a.collection in astron_vo.COLLECTIONS:
        t = astron_vo.catalog(a.collection, _target(a.target), a.radius, where=a.where)
    elif a.where:
        raise AchirdError("--where works for ASTRON collections only.")
    else:
        t = catalogs.survey(a.collection, _target(a.target), a.radius)
    _emit(t, a.out)
    return 0


def cutout(a) -> int:
    from achird_radio.data_access import lofar_surveys

    print(lofar_surveys.cutout(_target(a.target), a.size, a.out, a.release, a.low))
    return 0


def stage(a) -> int:
    from achird_radio.data_access import lta

    s = lta.StageIT()
    surls = lta.read_surls(a.file)
    n = s.stage(surls)
    print(f"Request {n} for {len(surls)} files")
    if a.wait:
        print(s.wait(n, on_update=lambda x: print(x, flush=True)))
    return 0


def fetch(a) -> int:
    from achird_radio.data_access import lta

    r = lta.download_staged(a.file, a.macaroon, a.dest, a.parallel)
    print(f"{len(r.done)} files downloaded, {len(r.failed)} failed")
    for i, why in r.failed:
        print(f"{i.url}: {why}", file=sys.stderr)
    return 1 if r.failed else 0


def workflow(a) -> int:
    from achird_radio.workflows import common

    if a.action == "list":
        for k, v in common.available().items():
            print(f"{k:24s} {v}")
        return 0
    if not a.name:
        raise AchirdError("Give the name of a workflow; achird radio workflow list shows them.")
    if a.action == "show":
        print((common.HERE / a.name / "config.yaml").read_text(encoding="utf-8") if a.name in common.available() else common.default_config(a.name))
        return 0
    work = Path(a.workdir or f"runs/{a.name}")
    settings = common.assignments(a.set or [])
    if a.action == "init":
        print(common.prepare(a.name, work, a.config, settings))
        return 0
    report = common.run(a.name, work, a.config, settings, a.cores, a.dry_run, a.snakemake)
    if a.dry_run:
        print((work / "logs" / "snakemake.log").read_text(encoding="utf-8"))
        return 0
    print(report)
    s = common.read_json(report.parent / "summary.json")
    if not a.no_db:
        _candidates(work, a.db)
    checks, status = s["checks"], s["status"]
    if status == "passed":
        print(f"All {len(checks)} checks passed." + ("" if s["data_kind"] == "SYNTHETIC" else " They look for known problems, and cannot show that a result is right."))
    failed, skipped = [c for c in checks if c["ran"] and not c["passed"]], [c for c in checks if not c["ran"]]
    if failed:
        print(f"{len(failed)} of {len(checks)} checks FAILED:", *(f"  {c['name']}" for c in failed), sep="\n")
    if skipped:
        print(f"{len(skipped)} of {len(checks)} checks could NOT RUN, so the results are not fully checked:", *(f"  {c['name']}: {c['note']}" for c in skipped), sep="\n")
    if not checks:
        print("NO CHECK RAN, so the results are not checked.")
    return {"passed": 0, "failed": 2, "incomplete": 3}[status]


def _candidates(work: Path, db: str | None, everything: bool = False) -> int:
    """Put the finds of a run in the candidate database, and say what happened. Returns how many there were."""
    from achird_radio.workflows import candidates as C

    done, db = C.register(work, db, everything)
    if done:
        print(f"{len(done)} candidates in {db}, {sum(new for _, new in done)} of them new. To see them: achird candidates --db {db} list")
    return len(done)


def candidates(a) -> int:
    for w in a.workdir:
        if not _candidates(Path(w), a.db, everything=a.all):
            print(f"{w}: no candidates. Only the workflow transient_timedomain searches for them. To add rows of another table: achird candidates add TABLE --where CONDITION --reason TEXT")
    return 0


def image(a) -> int:
    out = Path(a.out)
    if a.engine == "builtin":
        from achird_radio.imaging import quicklook

        q = quicklook.image_ms(a.ms, a.npix, a.cell, a.column, robust=a.robust, niter=a.niter)
        print((q.restored or q.dirty).write(out if out.suffix == ".fits" else out.with_suffix(".fits")))
        return 0
    from achird_radio.imaging import wsclean

    r = wsclean.image(a.ms, out.with_suffix(""), wsclean.WSCleanConfig(size=a.npix, scale_arcsec=a.cell, weight=f"briggs {a.robust}", niter=a.niter, column=a.column))
    print(r.image)
    return 0


def find(a) -> int:
    from achird_radio.core.image import read_image
    from achird_radio.source_finding import catalog as cats

    if a.engine is None:
        from importlib.util import find_spec

        a.engine = "pybdsf" if find_spec("bdsf") else "builtin"
        if a.engine == "builtin":
            print("PyBDSF is not installed, so the built-in finder is used.", file=sys.stderr)
    if a.engine == "pybdsf":
        from achird_radio.source_finding import pybdsf

        t = pybdsf.run(a.image, Path(a.out).resolve().parent / (Path(a.out).stem + "_pybdsf"), pybdsf.PyBDSFConfig(a.peak, a.island)).sources
    else:
        from achird_radio.source_finding import gaussfit

        t = gaussfit.find_sources(read_image(a.image), gaussfit.FinderConfig(a.peak, a.island))
    cats.write_catalog(t, a.out)
    print(f"{len(t)} sources written to {a.out}")
    return 0


def rmsynth(a) -> int:
    from achird_radio.polarimetry import rmsynth as R

    for k, p in R.synthesize_cubes(a.q, a.u, a.prefix, phi_max=a.phi_max, min_snr=a.min_snr).items():
        print(f"{k:10s} {p}")
    return 0


def container(a) -> int:
    """Run any other ``achird-radio`` command in the container. It sees the current folder and every file or folder given with a full path."""
    import subprocess

    from achird_radio.core.external import ToolRunner, container_path

    r = ToolRunner.from_environment()
    if r.backend == "native":
        raise AchirdError(f"Set ACHIRD_RADIO_CONTAINER first, for example to docker:achird-radio:{__version__}. The README explains how to build that image.")
    if not a.args:
        raise AchirdError("Give the command to run, for example: achird radio container workflow run lofar_lta_continuum")
    mounts = [p for p in map(Path, a.args) if p.is_absolute() and p.exists()]
    given = [*(y for x, y in zip(a.args, a.args[1:]) if x == "--db"), *(x[5:] for x in a.args if x.startswith("--db="))]
    if a.args[0] in ("workflow", "candidates"):  # these write to the shared candidate database, which lies in another folder
        from achird.candidates import default_db

        db = Path(default_db()).resolve()
        db.parent.mkdir(parents=True, exist_ok=True)
        r.env = {**r.env, "ACHIRD_DB": container_path(str(db)) if os.name == "nt" else str(db)}
        given.append(str(db))
    mounts += [p.parent for p in map(Path, given) if p.is_absolute() and p.parent.is_dir()]
    args = [x.replace("\\", "/") for x in a.args] if os.name == "nt" else a.args
    cmd = r.wrap(["achird-radio", *args], Path.cwd(), mounts, network=True)
    if r.backend == "docker":  # names only, so that no token appears in the list of running programs
        cmd[2:2] = [x for k in ("MAST_API_TOKEN", "STAGEIT_API_TOKEN") if k in os.environ for x in ("--env", k)]
    try:
        return subprocess.call(cmd)
    except FileNotFoundError as exc:
        raise AchirdError(f"{cmd[0]} was not found. Install it, and start it if it is Docker Desktop.") from exc


def doctor(a) -> int:
    """What works on this machine."""
    from achird_radio.core.external import ToolRunner
    from achird_radio.core.provenance import versions

    v = versions()
    print(f"Achird Radio {__version__}, Python {v.get('python', sys.version.split()[0])}, {os.cpu_count()} processors")
    try:
        from achird_radio import _kernels  # noqa: F401

        print("ok       compiled kernels")
        kernels = True
    except ImportError as exc:
        print(f"missing  compiled kernels ({exc}); reinstall the package")
        kernels = False
    from importlib.util import find_spec

    from achird_radio.core.errors import container_only

    for mod, why in (("casacore", "Measurement Sets (extra: ms)"), ("spectral_cube", "large cubes (extra: cubes)"), ("bdsf", "PyBDSF (extra: finding)"), ("emcee", "Bayesian fits (extra: stats)"), ("sklearn", "machine learning (extra: stats)"), ("snakemake", "workflows (extra: workflows)"), ("casatools", "tclean fallback (extra: casa)"), ("mpi4py", "MPI (extra: mpi)"), ("cupy", "GPU arrays")):
        found = find_spec(mod) is not None
        print(f"{'ok' if found else 'missing':8s} {mod}: {why}" + ("; not available for this system, use achird radio container" if not found and container_only(mod) else ""))
    r = ToolRunner.from_environment()
    print(f"External tools: {r.backend}{' ' + r.image if r.image else ''}")
    for prog, why in (("wsclean", "imaging"), ("aoflagger", "flagging"), ("DP3", "LOFAR calibration")):
        print(f"{'ok' if r.available(prog) else 'missing':8s} {prog}: {why}")
    return 0 if kernels else 1


def bench(a) -> int:
    from achird_radio import bench as B

    t = B.run(a.names or None)
    _emit(t, a.out)
    return 0


def parser(prog: str = "achird-radio") -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog=prog, description="Tools for public radio-telescope data.")
    p.add_argument("--version", action="version", version=f"achird-radio {__version__}")
    p.add_argument("--debug", action="store_true", help="show the full error trace")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    def add(name: str, f, text: str, *args: tuple[tuple[str, ...], dict[str, Any]]) -> None:
        q = sub.add_parser(name, help=text, description=text)
        for names, kw in args:
            q.add_argument(*names, **kw)
        q.set_defaults(run=f)

    def o(*names: str, **kw: Any) -> tuple[tuple[str, ...], dict[str, Any]]:
        return names, kw

    out = o("-o", "--out", help="output file; the extension sets the format (.ecsv, .fits, .csv)")
    where = o("target", help="name, or RA,Dec in degrees such as 150.1,2.2 (for a negative RA or a leading minus sign, write -- first)")
    add("archives", archives, "List the archives, or check whether they answer.", o("names", nargs="*"), o("--check", action="store_true"), out)
    add("search", search, "Search several archives at one position.", where, o("-r", "--radius", type=float, default=0.05, help="degrees"), o("-a", "--archives", nargs="+"), o("--product", help="image, cube, visibility or spectrum"),
        o("--freq-mhz", nargs=2, metavar=("LOW", "HIGH")), o("--top", type=int, default=1000), out)
    add("catalog", catalog, "Download part of a survey catalogue.", o("collection", help="for example lotss_dr3, apertif_dr1, nvss, first"), where, o("-r", "--radius", type=float, default=0.25, help="degrees"),
        o("--where", action="append", help="extra ADQL condition; may be repeated"), out)
    add("cutout", cutout, "Download a LoTSS image cutout.", where, o("-s", "--size", type=float, default=5.0, help="arcmin"), o("--release", default="lotss_dr3"), o("--low", action="store_true", help="20 arcsec resolution"), o("-o", "--out", default="cutout.fits"))
    add("stage", stage, "Ask the LOFAR archive to copy files from tape to disk. Needs a StageIT token.", o("file", help="text file with one SURL per line"), o("--wait", action="store_true"))
    add("fetch", fetch, "Download staged LOFAR files.", o("file", help="webdav list from StageIT"), o("--macaroon", required=True, help="file with the access token"), o("-d", "--dest", default="data"), o("--parallel", type=int, default=4))
    add("workflow", workflow, "List, show, prepare or run a workflow.", o("action", choices=("list", "show", "init", "run")), o("name", nargs="?"), o("-w", "--workdir", help="by default runs/NAME"), o("-c", "--config", help="YAML file"),
        o("-s", "--set", action="append", metavar="KEY=VALUE", help="for example -s mode=live"), o("-j", "--cores", type=int), o("-n", "--dry-run", action="store_true"),
        o("--db", help="candidate database for what the run finds; by default the one that all ACHIRD tools share, and for simulated data one in the folder of the run"), o("--no-db", action="store_true", help="do not put candidates in a database"), o("--snakemake", nargs=argparse.REMAINDER, help="everything after this goes to Snakemake"))
    add("candidates", candidates, "Put the finds of finished workflow runs in ACHIRD's candidate database.", o("workdir", nargs="+", help="folder of a run"), o("--db", help="by default the one that all ACHIRD tools share, and for simulated data one in the folder of the run"), o("--all", action="store_true", help="also when there are suspiciously many"))
    add("image", image, "Image a Measurement Set.", o("ms"), o("out"), o("--npix", type=int, default=1024), o("--cell", type=float, default=6.0, help="arcsec"), o("--niter", type=int, default=0), o("--robust", type=float, default=0.0), o("--column", default="DATA"),
        o("--engine", choices=("builtin", "wsclean"), default="builtin", help="the built-in imager is for quick looks"))
    add("find", find, "Make a source catalogue from an image.", o("image"), o("out"), o("--engine", choices=("builtin", "pybdsf"), help="by default PyBDSF, or the built-in finder where PyBDSF is not installed"), o("--peak", type=float, default=5.0, help="sigma"), o("--island", type=float, default=3.0, help="sigma"))
    add("rmsynth", rmsynth, "RM synthesis of Stokes Q and U cubes.", o("q"), o("u"), o("prefix"), o("--phi-max", type=float, help="rad/m²"), o("--min-snr", type=float, default=8.0))
    add("container", container, "Run an achird-radio command in the container, for parts that this system does not have.", o("args", nargs=argparse.REMAINDER, metavar="COMMAND", help="for example: workflow run lofar_lta_continuum -w runs/lofar"))
    add("doctor", doctor, "Show which parts work on this machine.")
    add("bench", bench, "Measure the speed of the main steps.", o("names", nargs="*"), out)
    return p


def main(argv: Sequence[str] | None = None, prog: str = "achird-radio") -> int:
    for s in (sys.stdout, sys.stderr):  # the default encoding on Windows lacks characters such as σ; print ? instead of stopping
        if hasattr(s, "reconfigure"):
            s.reconfigure(errors="replace")
    a = parser(prog).parse_args(argv)
    try:
        return a.run(a)
    except BrokenPipeError:  # the output goes to a program that stopped reading, such as head
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        return 0
    except (AchirdError, FileNotFoundError) as exc:
        if a.debug:
            raise
        print(f"{prog}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
