"""Configuration files and logging.

Configuration files are JSON or YAML with the fields of
:class:`astron.pipeline.AnalysisConfig` (see ``examples/config/analysis.yaml``).
Unknown keys are an error, so a typo cannot silently fall back to a default.

Secrets never belong in configuration files: archive tokens are read from
environment variables (``MAST_API_TOKEN``, ``RUBIN_RSP_TOKEN``).
"""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path
from typing import Any

from astron.core.errors import InvalidDataError

SECRET_HINTS = ("token", "password", "secret", "api_key", "apikey")


def load_config_file(path: str | Path) -> dict[str, Any]:
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    if path.suffix.lower() in (".yaml", ".yml"):
        import yaml

        data = yaml.safe_load(text) or {}
    else:
        data = json.loads(text)
    if not isinstance(data, dict):
        raise InvalidDataError(f"{path.name}: configuration must be a mapping.")
    bad = [k for k in _walk_keys(data) if any(h in k.lower() for h in SECRET_HINTS)]
    if bad:
        raise InvalidDataError(f"{path.name}: keys {bad} look like secrets. Put credentials in environment variables.")
    return data


def _walk_keys(d: dict) -> list[str]:
    out = []
    for k, v in d.items():
        out.append(str(k))
        if isinstance(v, dict):
            out += _walk_keys(v)
    return out


def analysis_config(data: dict[str, Any] | None):
    from dataclasses import fields

    from astron.anomaly.ensemble import AnomalyConfig
    from astron.pipeline import AnalysisConfig

    data = dict(data or {})
    allowed = {f.name for f in fields(AnalysisConfig)}
    unknown = set(data) - allowed
    if unknown:
        raise InvalidDataError(f"Unknown analysis settings {sorted(unknown)}; allowed: {sorted(allowed)}.")
    an = data.get("anomaly", {}) or {}
    a_allowed = {f.name for f in fields(AnomalyConfig)}
    if set(an) - a_allowed:
        raise InvalidDataError(f"Unknown anomaly settings {sorted(set(an) - a_allowed)}; allowed: {sorted(a_allowed)}.")
    return AnalysisConfig.from_dict(data)


def setup_logging(verbosity: int = 0, log_file: str | Path | None = None) -> None:
    level = logging.WARNING if verbosity < 0 else logging.INFO if verbosity == 0 else logging.DEBUG
    handlers: list[logging.Handler] = [logging.StreamHandler(sys.stderr)]
    if log_file:
        Path(log_file).parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(log_file, encoding="utf-8"))
    logging.basicConfig(level=level, format="%(asctime)s %(levelname)-7s %(name)s: %(message)s",
                        datefmt="%H:%M:%S", handlers=handlers, force=True)
    for noisy in ("matplotlib", "PIL", "urllib3", "asdf"):
        logging.getLogger(noisy).setLevel(logging.WARNING)
