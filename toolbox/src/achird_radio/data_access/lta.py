"""LOFAR Long Term Archive: finding data, staging them from tape with StageIT, and downloading them.

The steps, in the order they are needed::

    surls  = lta.read_surls("surls.txt")                       # exported from https://lta.lofar.eu, or lta.search_correlated(...)
    stager = lta.StageIT()                                     # token from the environment or ~/.stagingrc
    req    = stager.stage(surls)                               # tape to disk; takes minutes to days
    stager.wait(req)
    lta.download_staged("webdav.txt", "macaroon.txt", "raw/")  # both files come with the "data ready" message
    stager.release(surls)                                      # frees the disk pool for others

**Access.** Staging and downloading always need an LTA account with user privileges, also for public data. Proprietary data also need membership
of the project. Nothing here gets around that: a refused request is reported as an :class:`AuthenticationRequired` error.

**Verified against.** ASTRON documents the request endpoint, the token header, the ``surls`` and ``request_type`` fields, the ``id`` in the reply, the list of
request states and the macaroon downloads. The address for reading the state of a request follows the usual REST form and is not documented in the
pages that could be read. It has not been used against the live service.
"""

from __future__ import annotations

import os
import re
import time
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

from astropy.table import Table

from achird_radio.core.errors import ArchiveError, AuthenticationRequired, InvalidDataError, need
from achird_radio.data_access.retrieve import BulkResult, Item, fetch_all

STAGEIT = "https://sdc.astron.nl/stageit/api/staging"
SITES = {"SURF Amsterdam": (".sara.nl", ".surfsara.nl", ".surf.nl"), "FZ Jülich": (".fz-juelich.de",), "PSNC Poznań": (".psnc.pl",)}
STATES_BUSY = ("new", "on hold", "scheduled", "in progress")
STATES_END = ("success", "partial success", "failed", "aborted")
_LOFAR = re.compile(r"(?P<project>[A-Za-z0-9_]+)/(?P<sasid>\d+)/(?P<file>L(?P<obs>\d+)(?:_SAP(?P<sap>\d+))?(?:_(?:SB|B)(?P<sb>\d+))?[^/]*?)(?:_(?P<hash>[0-9a-f]{8}))?\.tar$")


@dataclass(frozen=True)
class Surl:
    url: str
    site: str
    project: str | None = None
    sas_id: str | None = None
    subband: int | None = None
    filename: str = ""


def parse_surl(url: str) -> Surl:
    """Read site, project, SAS ID and sub-band from a storage address (``srm://...``)."""
    url = url.strip()
    u = urlparse(url)
    if u.scheme != "srm" or not u.hostname:
        raise InvalidDataError(f"{url!r} is not an LTA storage address; it should start with srm://.")
    site = next((s for s, ends in SITES.items() if any(("." + u.hostname).endswith(e) for e in ends)), None)
    if site is None:
        raise InvalidDataError(f"{u.hostname} is not one of the three LTA sites.")
    m = _LOFAR.search(u.path)
    return Surl(url, site, m["project"] if m else None, m["sasid"] if m else None, int(m["sb"]) if m and m["sb"] else None, Path(u.path).name)


def read_surls(path: str | Path) -> list[Surl]:
    """Read a text file with one address per line. Duplicates are dropped, comments and empty lines skipped."""
    lines = [x.strip() for x in Path(path).read_text(encoding="utf-8-sig").splitlines()]
    return [parse_surl(x) for x in dict.fromkeys(x for x in lines if x and not x.startswith("#"))]


def _token(explicit: str | None = None) -> str:
    if explicit or os.environ.get("STAGEIT_API_TOKEN"):
        return explicit or os.environ["STAGEIT_API_TOKEN"]
    rc = Path.home() / ".stagingrc"
    if rc.exists():
        for line in rc.read_text(encoding="utf-8-sig").splitlines():
            k, _, v = line.partition("=")
            if k.strip() == "api_token" and v.strip():
                return v.strip()
    raise AuthenticationRequired("StageIT needs an API token. Log in at https://sdc.astron.nl/stageit, request a token on your profile page, and set "
                                 "STAGEIT_API_TOKEN or put api_token=... in ~/.stagingrc.")


class StageIT:
    """Client for ASTRON's staging service."""

    def __init__(self, token: str | None = None, base: str = STAGEIT, session: Any = None, timeout: float = 60.0) -> None:
        self._auth = _token(token)
        self.base = base.rstrip("/")
        self.timeout = timeout
        self._session = session or need("requests", purpose="staging").Session()

    def _call(self, method: str, path: str, body: dict | None = None) -> Any:
        url = f"{self.base}/{path}"
        try:
            r = self._session.request(method, url, json=body, headers={"Authorization": f"token {self._auth}", "Accept": "application/json"},
                                      timeout=self.timeout, allow_redirects=False)
        except Exception as exc:  # noqa: BLE001
            raise ArchiveError(f"StageIT could not be reached: {type(exc).__name__}") from exc
        if r.status_code in (401, 403) or r.is_redirect:
            raise AuthenticationRequired(f"StageIT refused the request (HTTP {r.status_code}). Check the token, and that the account has LTA user privileges.")
        if r.status_code >= 400:
            raise ArchiveError(f"StageIT answered HTTP {r.status_code}: {r.text[:300]}")
        return r.json() if r.content else None

    def _request(self, surls: Iterable[Surl | str], kind: str) -> int:
        urls = [parse_surl(s).url if isinstance(s, str) else s.url for s in surls]
        if not urls:
            raise InvalidDataError("No addresses were given.")
        reply = self._call("POST", "requests/", {"surls": urls, "request_type": kind})
        if not isinstance(reply, dict) or "id" not in reply:
            raise ArchiveError(f"StageIT gave an unexpected reply: {str(reply)[:200]}")
        return int(reply["id"])

    def stage(self, surls: Iterable[Surl | str]) -> int:
        """Ask for files to be copied from tape to disk. Returns the request number."""
        return self._request(surls, "stage")

    def release(self, surls: Iterable[Surl | str]) -> int:
        """Release files that have been downloaded, so the disk space can be used by others."""
        return self._request(surls, "release")

    def status(self, request_id: int) -> dict[str, Any]:
        d = self._call("GET", f"requests/{int(request_id)}/")
        if not isinstance(d, dict):
            raise ArchiveError(f"StageIT gave an unexpected reply for request {request_id}.")
        text = str(d.get("status", d.get("state", ""))).lower().replace("_", " ").strip()
        return {**d, "state": text}

    def wait(self, request_id: int, poll_s: float = 120.0, timeout_s: float = 7 * 86400, on_update: Callable[[str], None] | None = None,
             sleep: Callable[[float], None] = time.sleep) -> dict[str, Any]:
        """Wait until a request has ended. ``partial success`` is returned, not raised: some files are then missing."""
        t0, last = time.monotonic(), None
        while True:
            d = self.status(request_id)
            if d["state"] != last and on_update:
                on_update(d["state"])
            last = d["state"]
            if last in STATES_END:
                if last in ("failed", "aborted"):
                    raise ArchiveError(f"Stage request {request_id} ended as '{last}'.")
                return d
            if last not in STATES_BUSY:
                raise ArchiveError(f"Stage request {request_id} has the unknown state {last!r}.")
            if time.monotonic() - t0 > timeout_s:
                raise ArchiveError(f"Stage request {request_id} is still '{last}' after {timeout_s / 3600:.0f} h.")
            sleep(poll_s)


def read_macaroon(path: str | Path) -> str:
    """Read a macaroon from a plain text file or an rclone configuration (``bearer_token = ...``)."""
    text = Path(path).read_text(encoding="utf-8-sig").strip()
    m = re.search(r"bearer_token\s*=\s*(\S+)", text)
    tok = m[1] if m else text
    if not tok or re.search(r"\s", tok):
        raise InvalidDataError(f"{path} does not contain a single macaroon. There is one per site; pass the file that belongs to this site.")
    return tok


def download_staged(webdav_list: str | Path | Sequence[str], macaroon: str | Path, dest: str | Path, parallel: int = 4, session_factory: Any = None) -> BulkResult:
    """Download staged files with the WebDAV list and macaroon that StageIT provides.

    Macaroons belong to one site and expire after some days. All addresses must therefore be on one host. At most four transfers run at once,
    as ASTRON asks. The grid sites use certificates that some systems do not trust; install the IGTF certificates and set
    ``REQUESTS_CA_BUNDLE`` rather than switching verification off.
    """
    urls = [str(u) for u in webdav_list] if not isinstance(webdav_list, (str, Path)) else \
        [x.strip() for x in Path(webdav_list).read_text(encoding="utf-8-sig").splitlines() if x.strip() and not x.startswith("#")]
    hosts = {urlparse(u).hostname for u in urls}
    if len(hosts) != 1:
        raise InvalidDataError(f"The list has addresses on {len(hosts)} hosts ({sorted(map(str, hosts))}); download one site at a time, each with its own macaroon.")
    if any(k in urlparse(u).query.lower() for u in urls for k in ("authz", "macaroon")):
        raise InvalidDataError("These addresses contain the macaroon itself. Use the plain list, so that the token does not end up in logs.")
    return fetch_all([Item(u) for u in urls], dest, archive="lofar_lta", parallel=parallel, bearer_token=read_macaroon(macaroon), session_factory=session_factory)


def search_correlated(project: str | None = None, *, sas_id: str | None = None, freq_range_mhz: tuple[float, float] | None = None, limit: int = 1000) -> Table:
    """Search the LTA catalogue for correlated data with ASTRON's ``awlofar`` client.

    ``awlofar`` is installed from ASTRON's instructions (it is not on PyPI) and reads its account from ``~/.awe/Environment.cfg``. Without it, search at
    https://lta.lofar.eu and use :func:`read_surls` on the exported list. ``project=None`` searches all public data.
    """
    ctx = need("awlofar.database.Context", purpose="LTA catalogue searches (see the ASTRON LTA documentation)").context
    ai = need("awlofar.main.aweimports")
    ctx.set_project(project or "ALL")
    cls = ai.CorrelatedDataProduct
    q = cls.isValid == 1
    if sas_id:
        q &= cls.observation.observationId == str(sas_id)
    if freq_range_mhz:
        q &= (cls.minimumFrequency >= freq_range_mhz[0]) & (cls.maximumFrequency <= freq_range_mhz[1])
    rows = []
    for i, dp in enumerate(q):
        if i >= limit:
            break
        f = ((ai.FileObject.data_object == dp) & (ai.FileObject.isValid > 0)).max("creation_date")
        if f is not None:
            rows.append((f.URI, float(dp.minimumFrequency), float(dp.maximumFrequency), int(f.filesize)))
    return Table(rows=rows or None, names=("surl", "freq_min_mhz", "freq_max_mhz", "size"), dtype=("U512", "f8", "f8", "i8"))
