"""Checksums, software versions, and provenance records.

Consolidates three earlier implementations (NGRST ``io.file_digest`` and
``export.package_versions``, RomanRecover ``provenance.py``, RomanArtifactLens
``reports/provenance.py``) into one set of key names.

Inputs are read and hashed. This module never writes to an input path.
"""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import sys
from dataclasses import asdict, dataclass, field
from datetime import UTC, datetime
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any

from achird.core.errors import IntegrityError

_CHUNK = 1 << 20
SIDECAR_SUFFIX = ".achird.json"
OLD_SIDECAR_SUFFIX = ".astron.json"  # written before the software was renamed; still read


def sidecar_path(path: Path) -> Path:
    """The acquisition record that belongs to a file: the new name, or the old one if only that exists."""
    new, old = (path.with_name(path.name + s) for s in (SIDECAR_SUFFIX, OLD_SIDECAR_SUFFIX))
    return old if old.exists() and not new.exists() else new


TRACKED_PACKAGES = (
    "achird",
    "numpy",
    "scipy",
    "pandas",
    "astropy",
    "photutils",
    "scikit-learn",
    "matplotlib",
    "astroquery",
    "roman_datamodels",
    "asdf",
    "gwcs",
    "reproject",
    "lightkurve",
    "stdatamodels",
)


def utc_now() -> str:
    """Current UTC time, ISO-8601, second precision, ``Z`` suffix."""
    return datetime.now(UTC).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def sha256_file(path: str | Path) -> tuple[str, int]:
    """Return ``(hex digest, size in bytes)`` of a file as it sits on disk."""
    digest = hashlib.sha256()
    size = 0
    with Path(path).open("rb") as handle:
        while chunk := handle.read(_CHUNK):
            digest.update(chunk)
            size += len(chunk)
    return digest.hexdigest(), size


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def verify_unchanged(path: str | Path, sha256: str, nbytes: int) -> None:
    """Raise :class:`IntegrityError` if the file no longer has this hash."""
    after, size = sha256_file(path)
    if after != sha256 or size != nbytes:
        raise IntegrityError(
            f"{path} changed on disk while it was being read. ACHIRD does not "
            "write to input files; another process may have modified it."
        )


def package_version(name: str) -> str | None:
    try:
        return version(name)
    except PackageNotFoundError:
        return None


def software_versions() -> dict[str, Any]:
    """Versions of the runtime stack. Packages that are not installed are omitted."""
    found = {name: package_version(name) for name in TRACKED_PACKAGES}
    return {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": {key: value for key, value in found.items() if value is not None},
        "achird_git_revision": _git_revision(),
    }


def _git_revision() -> str | None:
    root = Path(__file__).resolve().parents[3]
    if not (root / ".git").exists():
        return None
    try:
        result = subprocess.run(
            ["git", "-C", str(root), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    text = result.stdout.strip()
    return text or None


@dataclass
class ProvenanceRecord:
    """Where an observation came from and how it was opened.

    ``source_url`` and ``archive_id`` are filled only by the acquisition layer
    or by the caller. They are never guessed from a filename.
    """

    path: str | None
    filename: str | None
    sha256: str | None
    nbytes: int | None
    adapter: str
    adapter_version: str
    opened_utc: str = field(default_factory=utc_now)
    source_url: str | None = None
    archive: str | None = None
    archive_id: str | None = None
    reader: str | None = None
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def file_record(path: str | Path, role: str) -> dict[str, Any]:
    sha, size = sha256_file(path)
    return {"role": role, "path": str(Path(path)), "sha256": sha, "nbytes": size}


def write_json(path: str | Path, payload: Any) -> Path:
    """Write JSON with sorted keys and a trailing newline. Creates parents."""
    from achird.core.jsonutil import json_safe

    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(
        json.dumps(json_safe(payload), indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return target
