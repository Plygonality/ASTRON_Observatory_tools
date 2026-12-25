"""Bulk retrieval: verified, resumable downloads with a limit per host.

Files go through :func:`achird.acquisition.download`, which allows HTTPS to known hosts only, resumes partial files, checks sizes and
checksums, rejects error pages that arrive in place of data, makes raw data read-only and writes a sidecar with the origin.
"""

from __future__ import annotations

import logging
import tarfile
import threading
from collections.abc import Iterable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

from achird.acquisition.downloader import DownloadRecord, download

from achird_radio.core.errors import AchirdError, ArchiveError, InvalidDataError
from achird_radio.data_access import registry

logger = logging.getLogger(__name__)
FORMATS = ("FITS", "ASDF", "GZIP", "XML", "TEXT", "HDF5", "TAR")


def fetch(url: str, dest: str | Path, *, archive: str, filename: str | None = None, session: Any = None, bearer_token: str | None = None, **kw: Any) -> DownloadRecord:
    """Download one file from a registered archive."""
    a = registry.get(archive)
    kw.setdefault("allowed_formats", FORMATS)
    return download(url, dest, archive=a.key, filename=filename, allow_host=set(a.hosts), session=session, bearer_token=bearer_token, **kw)


@dataclass
class Item:
    url: str
    filename: str | None = None
    size: int | None = None
    checksum: str | None = None
    checksum_algorithm: str = "sha256"
    subdir: str = ""
    access_rights: str | None = None


@dataclass
class BulkResult:
    done: list[DownloadRecord]
    failed: list[tuple[Item, str]]

    def raise_on_failure(self) -> BulkResult:
        if self.failed:
            lines = "\n".join(f"  {i.filename or i.url}: {msg.splitlines()[0]}" for i, msg in self.failed[:10])
            raise ArchiveError(f"{len(self.failed)} of {len(self.failed) + len(self.done)} downloads failed:\n{lines}")
        return self


def fetch_all(items: Iterable[Item | str], dest: str | Path, *, archive: str, parallel: int | None = None, bearer_token: str | None = None,
              session_factory: Any = None, **kw: Any) -> BulkResult:
    """Download many files. One failure does not stop the others, and running the call again continues where it stopped.

    ``parallel`` cannot exceed what the archive asks for (``max_parallel`` in the registry).
    """
    items = [Item(i) if isinstance(i, str) else i for i in items]
    names = [f"{i.subdir}/{i.filename or Path(urlparse(i.url).path).name}" for i in items]
    dup = sorted({n for n in names if names.count(n) > 1}) if len(names) < 5000 else sorted(set(names)) if len(set(names)) < len(names) else []
    if dup:
        raise InvalidDataError(f"Several downloads would be written to the same file: {dup[:5]}. Set filename or subdir.")
    a = registry.get(archive)
    n = min(parallel or a.max_parallel, a.max_parallel)
    local = threading.local()

    def one(item: Item):
        if session_factory is not None and not hasattr(local, "session"):
            local.session = session_factory()
        try:
            return item, fetch(item.url, Path(dest) / item.subdir, archive=archive, filename=item.filename, expected_size=item.size,
                               expected_checksum=item.checksum, checksum_algorithm=item.checksum_algorithm, access_rights=item.access_rights,
                               bearer_token=bearer_token, session=getattr(local, "session", None), **kw), None
        except (AchirdError, OSError) as exc:  # reported per file; anything else is a bug and propagates
            logger.warning("download failed: %s: %s", item.url, exc)
            return item, None, f"{type(exc).__name__}: {exc}"

    with ThreadPoolExecutor(max_workers=max(1, n)) as pool:
        res = list(pool.map(one, items))
    return BulkResult([r for _, r, _ in res if r], [(i, m) for i, r, m in res if r is None])


def extract_tar(path: str | Path, dest: str | Path, max_bytes: int | None = None) -> list[Path]:
    """Unpack an archive such as a Measurement Set in a tar file. Members that would land outside ``dest`` are refused."""
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    with tarfile.open(path) as tar:
        members = tar.getmembers()
        total = sum(m.size for m in members)
        if max_bytes is not None and total > max_bytes:
            raise InvalidDataError(f"{path} unpacks to {total / 1e9:.1f} GB, more than the limit of {max_bytes / 1e9:.1f} GB.")
        try:
            tar.extractall(dest, filter="data")  # refuses absolute paths, .. and special files
        except tarfile.FilterError as exc:
            raise InvalidDataError(f"{path} contains an unsafe member: {exc}") from exc
    return sorted({dest / m.name.lstrip("./").split("/")[0] for m in members if m.name.strip("./")})
