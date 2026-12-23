"""MAST access. Behaviour follows the archive notes in RomanSpaceTelescope/roman-mast-tools:
searches are slow, capped at 5000 rows and sometimes rejected for no good reason, so split,
retry, and do time cuts here rather than on the server."""
import logging, re, time
import numpy as np
from astropy.time import Time

log = logging.getLogger("hunter")
COLS = ["fileSetName", "program", "detector", "optical_element", "exposure_type", "exposure_start_time"]
ROW_CAP = 5000


class Mast:
    def __init__(self, timeout=180):
        from astroquery.mast import MastMissions
        self.m = MastMissions(mission="roman_wfi")
        s = getattr(self.m, "_session", None)
        if s is not None:                       # astroquery itself sets no timeout
            send = s.request
            s.request = lambda *a, **k: send(*a, **{**k, "timeout": k.get("timeout") or timeout})

    def _query(self, **kw):
        for i in range(3):
            try:
                return self.m.query_criteria(**kw, select_cols=COLS, limit=ROW_CAP)
            except Exception as e:
                if i == 2:
                    raise
                log.warning("MAST query failed (%s), retrying", type(e).__name__)
                time.sleep(15 * 2 ** i)

    def exposures(self, programs):
        out = {}
        for p in programs or [None]:
            base = {"product_type": "l2", **({"program": p} if p else {})}
            t = self._query(**base) if p else None
            tables = [t]
            if t is None or len(t) >= ROW_CAP:
                tables = []
                for d in range(1, 19):
                    s = self._query(product_type="l2", detector=f"WFI{d:02d}", **({"program": p} if p else {}))
                    if s is not None and len(s) >= ROW_CAP:
                        log.warning("programme %s WFI%02d hit the %d row cap: results incomplete", p, d, ROW_CAP)
                    tables.append(s)
            for t in tables:
                for r in (t if t is not None else []):
                    row = parse_row(r)
                    if row:
                        out[row["name"]] = row
        return list(out.values())

    def fetch(self, name, path):
        """Download one per-detector source catalogue. False = not there (yet)."""
        st = self.m.download_file(f"{name}_cat.parquet", local_path=str(path), cache=False, verbose=False)
        return st[0] == "COMPLETE" and path.exists() and path.stat().st_size > 0

    def image(self, name):
        return self.m.get_product(f"{name}_cal.asdf")


def parse_row(r):
    name = str(r["fileSetName"])
    if not re.match(r"r\d{19}_\d{4}_wfi\d{2}_f\d{3}", name, re.I):     # imaging filters only
        return None
    if str(r["exposure_type"]) not in ("WFI_IMAGE", "--", "None", ""):
        return None
    try:
        mjd = to_mjd(r["exposure_start_time"])
    except Exception:
        return None
    if not np.isfinite(mjd):
        return None
    return dict(name=name, program=int(r["program"]), detector=str(r["detector"]).upper(),
                filter=re.search(r"_(f\d{3})", name, re.I)[1].upper(), mjd=mjd)


def to_mjd(v):
    try:
        v = float(v)
        return v - 2400000.5 if v > 2400000 else v
    except ValueError:
        s = re.sub(r"(\.\d{1,6})\d*", r"\1", str(v).replace(" ", "T")).rstrip("Z")
        return Time(s, scale="utc").mjd
