"""Shared parts of the workflows: configuration, run records, the report, and starting Snakemake."""

from __future__ import annotations

import getpass
import json
import os
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import yaml
from astron.core.jsonutil import json_safe

from apdt.core.errors import ExternalToolError, InvalidDataError, need

HERE = Path(__file__).parent
_FREE = {"extra", "columns"}  # configuration sections whose keys are up to the user
_PATHS = {"target_ms", "calibrator_ms", "target_surls", "calibrator_surls", "webdav_list", "macaroon_file", "file", "cube", "single_dish", "i_image", "q_cube", "u_cube", "catalog", "radio_catalog", "image", "images", "reference", "beamformed"}


def available() -> dict[str, str]:
    """Name and first configuration comment of every workflow."""
    out = {}
    for p in sorted(HERE.glob("*/Snakefile")):
        first = (p.parent / "config.yaml").read_text(encoding="utf-8").splitlines()[0]
        out[p.parent.name] = first.lstrip("# ").strip()
    return out


def _folder(name: str) -> Path:
    if name not in available():
        raise InvalidDataError(f"Unknown workflow {name!r}; available: {sorted(available())}.")
    return HERE / name


def default_config(name: str) -> dict[str, Any]:
    return yaml.safe_load((_folder(name) / "config.yaml").read_text(encoding="utf-8"))


_SCIENTIFIC = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)[eE][+-]?\d+")


def _numbers(v: Any) -> Any:
    """YAML reads ``230.538e9`` as text, because it wants a sign in the exponent. Turn such values into numbers."""
    if isinstance(v, dict):
        return {k: _numbers(x) for k, x in v.items()}
    if isinstance(v, list):
        return [_numbers(x) for x in v]
    return float(v) if isinstance(v, str) and _SCIENTIFIC.fullmatch(v) else v


def merge(base: dict[str, Any], new: dict[str, Any], where: str = "") -> dict[str, Any]:
    """Update a configuration. A key that the defaults do not have is an error, so a typing mistake cannot pass unnoticed."""
    out = dict(base)
    for k, v in new.items():
        if k not in base and where.rstrip(".") not in _FREE:
            raise InvalidDataError(f"Unknown setting {where}{k}. Known here: {sorted(base)}.")
        if isinstance(base.get(k), dict) and k not in _FREE:
            if not isinstance(v, dict):
                raise InvalidDataError(f"{where}{k} must be a section with {sorted(base[k])}.")
            v = merge(base[k], v, f"{where}{k}.")
        out[k] = v
    return out


def assignments(items: list[str]) -> dict[str, Any]:
    """Turn ``["imaging.niter=5000", "mode=live"]`` into a nested dictionary. Values are read as YAML."""
    out: dict[str, Any] = {}
    for i in items:
        key, sep, val = i.partition("=")
        if not sep or not key:
            raise InvalidDataError(f"Write settings as key=value, not {i!r}.")
        d = out
        *head, last = key.split(".")
        for h in head:
            d = d.setdefault(h, {})
        d[last] = _numbers(yaml.safe_load(val))
    return out


def _absolute(cfg: dict[str, Any], base: Path) -> dict[str, Any]:
    """Make paths of existing files absolute. The steps run in the work folder, where a path relative to the user's folder would not be found."""
    def one(v):
        return str((base / v).resolve()) if isinstance(v, str) and v and (base / v).exists() else v

    out = {}
    for k, v in cfg.items():
        out[k] = _absolute(v, base) if isinstance(v, dict) else [one(x) for x in v] if k in _PATHS and isinstance(v, list) else one(v) if k in _PATHS else v
    return out


def prepare(name: str, workdir: str | Path, config: str | Path | dict[str, Any] | None = None, settings: dict[str, Any] | None = None) -> Path:
    """Write the complete configuration of a run to ``workdir/config.yaml`` and return its path. A configuration that is already there is the starting point.

    Paths in ``settings`` are relative to the current folder, and paths in a configuration file are relative to that file.
    """
    work = Path(workdir)
    work.mkdir(parents=True, exist_ok=True)
    dst = work / "config.yaml"
    cfg = default_config(name)
    if dst.exists() and config is None:
        cfg = merge(cfg, yaml.safe_load(dst.read_text(encoding="utf-8")) or {})
    if config is not None:
        new = config if isinstance(config, dict) else yaml.safe_load(Path(config).read_text(encoding="utf-8")) or {}
        cfg = merge(cfg, _absolute(_numbers(new), Path.cwd() if isinstance(config, dict) else Path(config).resolve().parent))
    cfg = merge(cfg, _absolute(settings or {}, Path.cwd()))
    if cfg["mode"] not in ("synthetic", "live"):
        raise InvalidDataError("mode must be synthetic or live.")
    text = yaml.safe_dump(cfg, sort_keys=False, allow_unicode=True)
    if not dst.exists() or dst.read_text(encoding="utf-8") != text:
        dst.write_text(text, encoding="utf-8")
    return dst


def run(name: str, workdir: str | Path, config: str | Path | dict[str, Any] | None = None, settings: dict[str, Any] | None = None, cores: int | None = None, dry_run: bool = False,
        extra: list[str] | None = None) -> Path:
    """Run a workflow, or continue one that stopped. Steps that are complete are skipped. Returns the path of the report.

    ``extra`` passes options to Snakemake, such as ``["--executor", "slurm"]``.
    """
    if name == "lofar_lta_continuum":
        need("casacore.tables", "ms", "LOFAR visibilities")
    work = Path(workdir).resolve()
    cfg = prepare(name, work, config, settings)
    try:
        import snakemake  # noqa: F401
    except ImportError as exc:
        raise ExternalToolError("Install the workflow extra: pip install 'astron-public-data-toolbox[workflows]'.") from exc
    cmd = [sys.executable, "-m", "snakemake", "--snakefile", str(_folder(name) / "Snakefile"), "--directory", str(work), "--configfile", str(cfg), "--cores", str(cores or os.cpu_count() or 1),
           "--rerun-incomplete", "--show-failed-logs", "--rerun-triggers", "mtime", "params", "input", *(["--dry-run"] if dry_run else []), *(extra or [])]
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONUTF8": "1"}  # UTF-8: the logs contain units and Greek letters, which the default on Windows cannot write
    try:
        getpass.getuser()
    except (OSError, KeyError):  # a container that runs with a user number without a name; Snakemake asks for one
        env["USER"] = "user"
    done = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8", errors="replace")
    (work / "logs").mkdir(exist_ok=True)
    (work / "logs" / "snakemake.log").write_text(done.stdout, encoding="utf-8")
    if done.returncode:
        raise ExternalToolError(f"Workflow {name} stopped with status {done.returncode}. Full log: {work / 'logs' / 'snakemake.log'}\n{done.stdout[-3000:]}")
    return work / "report.md"


@dataclass
class Check:
    """One number with the range in which it is acceptable. ``value`` is None when the check could not run; ``note`` then gives the reason."""

    name: str
    value: float | None
    low: float
    high: float
    note: str = ""

    @property
    def ran(self) -> bool:
        return self.value is not None

    @property
    def passed(self) -> bool:
        return bool(self.value is not None and np.isfinite(self.value) and self.low <= self.value <= self.high)

    def to_dict(self) -> dict[str, Any]:
        return {"name": self.name, "value": self.value, "low": self.low, "high": self.high, "ran": self.ran, "passed": self.passed, "note": self.note}


@dataclass
class Report:
    """Collects results and writes ``summary.json`` and ``report.md``."""

    title: str
    synthetic: bool
    results: list[tuple[str, str]] = field(default_factory=list)
    checks: list[Check] = field(default_factory=list)
    figures: list[tuple[str, str]] = field(default_factory=list)
    limits: list[str] = field(default_factory=list)
    data: dict[str, Any] = field(default_factory=dict)

    def add(self, name: str, text: str, **data: Any) -> None:
        self.results.append((name, text))
        self.data.update(data)

    def check(self, name: str, value: float, low: float, high: float, note: str = "") -> None:
        self.checks.append(Check(name, float(value), low, high, note))

    def not_run(self, name: str, reason: str) -> None:
        """Record a check that these data do not allow. The report is then incomplete, never passed."""
        self.checks.append(Check(name, None, float("nan"), float("nan"), reason))

    @property
    def status(self) -> str:
        """``failed`` when a check failed, ``incomplete`` when one could not run or there are none, otherwise ``passed``."""
        if any(c.ran and not c.passed for c in self.checks):
            return "failed"
        return "passed" if self.checks and all(c.ran for c in self.checks) else "incomplete"

    def write(self, work: str | Path) -> Path:
        work = Path(work)
        L = [f"# {self.title}", ""]
        if self.synthetic:
            L += ["**SYNTHETIC DATA. Nothing in this report describes a real object.** The input was simulated, so the results can be compared with the truth.", ""]
        L += ["| Result | Value |", "|---|---|", *[f"| {a} | {b} |" for a, b in self.results], ""]
        L += ["## Checks", ""]
        if self.status == "incomplete":
            L += ["**These results are not fully checked.** " + ("A check that could not run is marked below, with the reason." if self.checks else "No check ran."), ""]
        if not self.synthetic:
            L += ["The true values are unknown for real data. The checks look for known problems, and cannot show that a result is right.", ""]
        if self.checks:
            L += ["| Check | Value | Accepted range | Result |", "|---|---|---|---|"]
            L += [f"| {c.name} | {c.value:.4g} | {c.low:.3g} to {c.high:.3g} | {'pass' if c.passed else '**FAIL**'} |" if c.value is not None else f"| {c.name} | | | **NOT RUN** |" for c in self.checks]
            L += [""] + [f"- {c.name}: {c.note}" for c in self.checks if c.note] + [""]
        for f, cap in self.figures:
            L += [f"![{cap}]({f})", "", f"*{cap}*", ""]
        if self.limits:
            L += ["## Limits", "", *[f"- {x}" for x in self.limits], ""]
        steps = []
        for p in sorted(work.glob("**/*.run.json"), key=lambda p: p.stat().st_mtime):
            d = json.loads(p.read_text(encoding="utf-8"))
            steps.append(f"| {d['step']} | {d['seconds']:.1f} | [{p.name}]({p.relative_to(work).as_posix()}) |")
        L += ["## Steps", "", "Each record lists parameters, input and output checksums, tool commands and software versions.", "", "| Step | Seconds | Record |", "|---|---|---|", *steps, ""]
        (work / "summary.json").write_text(json.dumps(json_safe({"title": self.title, "data_kind": "SYNTHETIC" if self.synthetic else "OBSERVATION", "results": self.data, "checks": [c.to_dict() for c in self.checks],
                                                                  "status": self.status, "passed": self.status == "passed"}), indent=2) + "\n", encoding="utf-8")
        out = work / "report.md"
        out.write_text("\n".join(L), encoding="utf-8")
        return out


def read_json(path: str | Path) -> dict[str, Any]:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path: str | Path, data: Any) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(json_safe(data), indent=2) + "\n", encoding="utf-8")
    return path
