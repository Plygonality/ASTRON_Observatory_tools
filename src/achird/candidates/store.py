"""Persistent candidate catalogue (SQLite).

Design rules
------------
* **Stable IDs.** ``AC-`` + 12 hex characters of SHA-256 over the source
  file's checksum and the centroid rounded to 0.5 pixel. Re-running the same
  file and configuration gives the same ID; a second detection is stored as
  another row in ``detections``, never as a duplicate candidate.
* **Designation.** ``ACHIRD-CAND Jhhmmss.ss±ddmmss.s`` from the first
  detection's coordinates (internal designation, not an IAU name).
* **Nothing is deleted.** SQLite triggers forbid ``DELETE`` on every table.
  Rejected candidates stay, with the reason and the evidence.
* **Every status change** is a row in ``transitions`` with UTC time, actor,
  reason and the evidence IDs it relied on. Allowed transitions and their
  evidence requirements are in :data:`TRANSITION_RULES`.
* **Actors.** ``software`` for automated steps; anything else is taken as a
  named person. ACHIRD cannot authenticate people: the actor field records a
  claim, which is why independent review requires a *different* name than the
  people who moved the candidate before.
"""

from __future__ import annotations

import hashlib
import json
import sqlite3
from collections.abc import Iterable
from contextlib import contextmanager
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from achird.core.errors import CandidateStateError, InvalidDataError, ScientificGuardError
from achird.core.jsonutil import json_safe
from achird.core.provenance import utc_now
from achird.core.vocabulary import CandidateStatus as S
from achird.core.vocabulary import DataKind, ScientificClass

SOFTWARE = "software"
EVIDENCE_KINDS = ("inspection", "injection_recovery", "crossmatch", "multiwavelength", "time_domain",
                  "spectroscopy", "manual_review", "independent_review", "external_reference", "other")

# (from, to) -> (evidence kinds of which at least one is needed, human actor required)
TRANSITION_RULES: dict[tuple[S, S], tuple[tuple[str, ...], bool]] = {
    (S.DETECTED, S.SCREENED): (("inspection", "manual_review"), False),
    (S.SCREENED, S.VALIDATED): (("inspection", "injection_recovery", "manual_review"), False),
    (S.VALIDATED, S.CROSS_MATCHED): (("crossmatch",), False),
    (S.CROSS_MATCHED, S.INVESTIGATED): (("manual_review", "multiwavelength", "time_domain", "spectroscopy"), True),
    (S.INVESTIGATED, S.INDEPENDENTLY_REVIEWED): (("independent_review",), True),
    (S.INDEPENDENTLY_REVIEWED, S.PUBLICATION_READY): (("manual_review", "independent_review", "external_reference"), True),
}
TERMINAL_OPTIONAL = (S.REJECTED, S.INCONCLUSIVE)

SCHEMA = """
CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS candidates (
  candidate_id TEXT PRIMARY KEY, designation TEXT, created_utc TEXT NOT NULL,
  ra REAL, dec REAL, x REAL, y REAL, source_file TEXT, source_sha256 TEXT,
  observatory TEXT, instrument TEXT, filter TEXT, data_kind TEXT NOT NULL,
  status TEXT NOT NULL, scientific_class TEXT NOT NULL, status_utc TEXT,
  anomaly_rank REAL, snr REAL, flags TEXT, selection_reason TEXT
);
CREATE TABLE IF NOT EXISTS detections (
  id INTEGER PRIMARY KEY AUTOINCREMENT, candidate_id TEXT NOT NULL REFERENCES candidates(candidate_id),
  run_id TEXT, utc TEXT, source_file TEXT, source_sha256 TEXT, x REAL, y REAL, ra REAL, dec REAL,
  snr REAL, anomaly_rank REAL, row_json TEXT
);
CREATE TABLE IF NOT EXISTS transitions (
  id INTEGER PRIMARY KEY AUTOINCREMENT, candidate_id TEXT NOT NULL REFERENCES candidates(candidate_id),
  utc TEXT NOT NULL, from_status TEXT, to_status TEXT NOT NULL, actor TEXT NOT NULL, reason TEXT NOT NULL,
  evidence_ids TEXT
);
CREATE TABLE IF NOT EXISTS evidence (
  id INTEGER PRIMARY KEY AUTOINCREMENT, candidate_id TEXT NOT NULL REFERENCES candidates(candidate_id),
  utc TEXT NOT NULL, kind TEXT NOT NULL, actor TEXT NOT NULL, summary TEXT NOT NULL, payload_json TEXT
);
CREATE TABLE IF NOT EXISTS classifications (
  id INTEGER PRIMARY KEY AUTOINCREMENT, candidate_id TEXT NOT NULL REFERENCES candidates(candidate_id),
  utc TEXT NOT NULL, scientific_class TEXT NOT NULL, actor TEXT NOT NULL, justification TEXT NOT NULL,
  evidence_ids TEXT
);
CREATE TABLE IF NOT EXISTS notes (
  id INTEGER PRIMARY KEY AUTOINCREMENT, candidate_id TEXT NOT NULL REFERENCES candidates(candidate_id),
  utc TEXT NOT NULL, author TEXT NOT NULL, text TEXT NOT NULL
);
"""
NO_DELETE = "CREATE TRIGGER IF NOT EXISTS no_delete_{t} BEFORE DELETE ON {t} BEGIN SELECT RAISE(ABORT, 'ACHIRD never deletes {t} rows'); END;"
TABLES = ("candidates", "detections", "transitions", "evidence", "classifications", "notes")


def candidate_id(source_sha256: str, x: float, y: float) -> str:
    key = f"{source_sha256}:{round(float(x) * 2) / 2:.1f}:{round(float(y) * 2) / 2:.1f}"
    return "AC-" + hashlib.sha256(key.encode()).hexdigest()[:12].upper()


def designation(ra: float | None, dec: float | None) -> str | None:
    if ra is None or dec is None or not (np.isfinite(ra) and np.isfinite(dec)):
        return None
    from astropy.coordinates import SkyCoord

    c = SkyCoord(ra, dec, unit="deg")
    h = c.ra.hms
    sign = "+" if dec >= 0 else "-"
    d = abs(c.dec.dms.d), abs(c.dec.dms.m), abs(c.dec.dms.s)
    return f"ACHIRD-CAND J{int(h.h):02d}{int(h.m):02d}{h.s:05.2f}{sign}{int(d[0]):02d}{int(d[1]):02d}{d[2]:04.1f}"


def _is_human(actor: str) -> bool:
    return bool(actor) and actor.strip().lower() not in (SOFTWARE, "achird", "astron", "")


class CandidateStore:
    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self._conn() as con:
            con.executescript(SCHEMA)
            for t in TABLES:
                con.execute(NO_DELETE.format(t=t))
            con.execute("INSERT OR IGNORE INTO meta VALUES ('schema', 'achird.candidates/1')")
            con.execute("INSERT OR IGNORE INTO meta VALUES ('created_utc', ?)", (utc_now(),))

    @contextmanager
    def _conn(self):
        con = sqlite3.connect(self.path)
        con.row_factory = sqlite3.Row
        con.execute("PRAGMA foreign_keys = ON")
        try:
            yield con
            con.commit()
        finally:
            con.close()

    # ---------------------------------------------------------------- ingest
    def add_from_analysis(self, result, run_id: str | None = None, rows: pd.DataFrame | None = None) -> list[str]:
        """Register an analysis's candidates (or ``rows``); returns candidate IDs."""
        obs = result.observation
        sha = obs.provenance.sha256 or "NO-CHECKSUM"
        frame = result.candidates if rows is None else rows
        ids = []
        now = utc_now()
        run_id = run_id or result.run_record.get("utc")
        with self._conn() as con:
            for _, r in frame.iterrows():
                x, y = float(r["x_centroid"]), float(r["y_centroid"])
                ra = float(r["ra"]) if "ra" in r and pd.notna(r["ra"]) else None
                dec = float(r["dec"]) if "dec" in r and pd.notna(r["dec"]) else None
                cid = candidate_id(sha, x, y)
                exists = con.execute("SELECT 1 FROM candidates WHERE candidate_id=?", (cid,)).fetchone()
                if not exists:
                    con.execute(
                        "INSERT INTO candidates VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                        (cid, designation(ra, dec), now, ra, dec, x, y, obs.provenance.filename, sha,
                         obs.observatory, obs.instrument, obs.filter_name, obs.data_kind.value,
                         S.DETECTED.value, ScientificClass.DETECTED_SIGNAL.value, now,
                         _f(r.get("anomaly_rank")), _f(r.get("snr")), str(r.get("rule_flags", "") or ""),
                         str(r.get("selection_reasons", r.get("selection_reason", "")) or "")))
                    con.execute("INSERT INTO transitions (candidate_id, utc, from_status, to_status, actor, reason, evidence_ids) "
                                "VALUES (?,?,?,?,?,?,?)",
                                (cid, now, None, S.DETECTED.value, SOFTWARE, "Selected by the ACHIRD pipeline.", "[]"))
                con.execute("INSERT INTO detections (candidate_id, run_id, utc, source_file, source_sha256, x, y, ra, dec, "
                            "snr, anomaly_rank, row_json) VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                            (cid, run_id, now, obs.provenance.filename, sha, x, y, ra, dec, _f(r.get("snr")),
                             _f(r.get("anomaly_rank")), json.dumps(json_safe(r.to_dict()))))
                ids.append(cid)
        return ids

    # ---------------------------------------------------------------- reads
    def get(self, cid: str) -> dict[str, Any]:
        with self._conn() as con:
            row = con.execute("SELECT * FROM candidates WHERE candidate_id=?", (cid,)).fetchone()
            if row is None:
                raise InvalidDataError(f"No candidate {cid}.")
            out = dict(row)
            for t in ("detections", "transitions", "evidence", "classifications", "notes"):
                out[t] = [dict(r) for r in con.execute(f"SELECT * FROM {t} WHERE candidate_id=? ORDER BY id", (cid,))]
        for e in out["evidence"]:
            e["payload"] = json.loads(e.pop("payload_json") or "null")
        return out

    def list(self, status: str | Iterable[str] | None = None, include_rejected: bool = True) -> pd.DataFrame:
        q = "SELECT * FROM candidates"
        args: list = []
        cond = []
        if status:
            st = [status] if isinstance(status, str) else list(status)
            cond.append(f"status IN ({','.join('?' * len(st))})")
            args += st
        if not include_rejected:
            cond.append("status != 'REJECTED'")
        if cond:
            q += " WHERE " + " AND ".join(cond)
        with self._conn() as con:
            return pd.read_sql_query(q + " ORDER BY created_utc, candidate_id", con, params=args)

    def find_nearby(self, ra: float, dec: float, radius_arcsec: float = 1.0) -> pd.DataFrame:
        df = self.list()
        df = df.dropna(subset=["ra", "dec"])
        if df.empty:
            return df
        from achird.crossmatch.engine import _sep_arcsec

        df["separation_arcsec"] = _sep_arcsec(ra, dec, df["ra"].to_numpy(float), df["dec"].to_numpy(float))
        return df[df["separation_arcsec"] <= radius_arcsec].sort_values("separation_arcsec")

    # ---------------------------------------------------------------- writes
    def add_evidence(self, cid: str, kind: str, summary: str, payload: Any = None, actor: str = SOFTWARE) -> int:
        if kind not in EVIDENCE_KINDS:
            raise InvalidDataError(f"Unknown evidence kind {kind!r}; allowed: {EVIDENCE_KINDS}.")
        if not summary.strip():
            raise InvalidDataError("Evidence needs a summary.")
        self._require(cid)
        with self._conn() as con:
            cur = con.execute("INSERT INTO evidence (candidate_id, utc, kind, actor, summary, payload_json) VALUES (?,?,?,?,?,?)",
                              (cid, utc_now(), kind, actor, summary, json.dumps(json_safe(payload))))
            return int(cur.lastrowid)

    def add_note(self, cid: str, text: str, author: str) -> int:
        self._require(cid)
        with self._conn() as con:
            cur = con.execute("INSERT INTO notes (candidate_id, utc, author, text) VALUES (?,?,?,?)",
                              (cid, utc_now(), author, text))
            return int(cur.lastrowid)

    def transition(self, cid: str, to: str | S, reason: str, actor: str = SOFTWARE,
                   evidence_ids: Iterable[int] = ()) -> None:
        to = S(to)
        cand = self.get(cid)
        cur = S(cand["status"])
        ev_ids = list(evidence_ids)
        if not reason or not reason.strip():
            raise CandidateStateError("Every status change needs a reason.")
        evidence = {e["id"]: e for e in cand["evidence"]}
        missing = [i for i in ev_ids if i not in evidence]
        if missing:
            raise CandidateStateError(f"Evidence {missing} does not belong to {cid}.")
        if to in TERMINAL_OPTIONAL:
            pass  # any state may be rejected or marked inconclusive, with a reason
        elif cur in TERMINAL_OPTIONAL and to == S.DETECTED:
            if not _is_human(actor):
                raise CandidateStateError("Re-opening a rejected/inconclusive candidate needs a named person.")
        else:
            rule = TRANSITION_RULES.get((cur, to))
            if rule is None:
                allowed = [t.value for (f, t) in TRANSITION_RULES if f == cur] + [t.value for t in TERMINAL_OPTIONAL]
                raise CandidateStateError(f"{cid}: {cur.value} → {to.value} is not allowed. Allowed: {allowed}.")
            kinds, human = rule
            if human and not _is_human(actor):
                raise CandidateStateError(f"{cur.value} → {to.value} must be made by a named person, not '{actor}'.")
            if not any(evidence[i]["kind"] in kinds for i in ev_ids):
                raise CandidateStateError(f"{cur.value} → {to.value} needs evidence of kind {kinds}; "
                                          "attach it with add_evidence and pass its id.")
            if to == S.VALIDATED:
                flagged = [i for i in ev_ids if evidence[i]["kind"] == "inspection"
                           and (evidence[i]["payload"] or {}).get("artefact_evidence") in ("STRONG", "MODERATE", "UNKNOWN")]
                reviewed = any(evidence[i]["kind"] == "manual_review" for i in ev_ids)
                if flagged and not reviewed:
                    raise CandidateStateError("Inspection flagged artefact evidence; validation needs a manual_review "
                                              "evidence item explaining why the candidate is kept.")
                if not _is_human(actor) and not any(evidence[i]["kind"] == "inspection" for i in ev_ids):
                    raise CandidateStateError("Automated validation needs an inspection evidence item with no flagged concerns.")
            if to == S.INDEPENDENTLY_REVIEWED:
                earlier = {t["actor"].strip().lower() for t in cand["transitions"] if _is_human(t["actor"])}
                reviewers = {evidence[i]["actor"].strip().lower() for i in ev_ids if evidence[i]["kind"] == "independent_review"}
                if not reviewers or reviewers <= earlier or actor.strip().lower() in earlier:
                    raise CandidateStateError("Independent review must be recorded by a person who has not moved this "
                                              f"candidate before (earlier actors: {sorted(earlier)}).")
        now = utc_now()
        with self._conn() as con:
            con.execute("INSERT INTO transitions (candidate_id, utc, from_status, to_status, actor, reason, evidence_ids) "
                        "VALUES (?,?,?,?,?,?,?)", (cid, now, cur.value, to.value, actor, reason, json.dumps(ev_ids)))
            con.execute("UPDATE candidates SET status=?, status_utc=? WHERE candidate_id=?", (to.value, now, cid))

    def classify(self, cid: str, scientific_class: str | ScientificClass, justification: str,
                 actor: str = SOFTWARE, evidence_ids: Iterable[int] = ()) -> None:
        from achird.candidates.classification import check_classification

        cls = ScientificClass(scientific_class)
        cand = self.get(cid)
        ev_ids = list(evidence_ids)
        check_classification(cand, cls, actor, ev_ids)
        if not justification.strip():
            raise ScientificGuardError("A classification needs a justification.")
        with self._conn() as con:
            con.execute("INSERT INTO classifications (candidate_id, utc, scientific_class, actor, justification, evidence_ids) "
                        "VALUES (?,?,?,?,?,?)", (cid, utc_now(), cls.value, actor, justification, json.dumps(ev_ids)))
            con.execute("UPDATE candidates SET scientific_class=? WHERE candidate_id=?", (cls.value, cid))

    def history(self, cid: str) -> pd.DataFrame:
        with self._conn() as con:
            return pd.read_sql_query("SELECT utc, from_status, to_status, actor, reason, evidence_ids FROM transitions "
                                     "WHERE candidate_id=? ORDER BY id", con, params=[cid])

    def _require(self, cid: str) -> None:
        with self._conn() as con:
            if con.execute("SELECT 1 FROM candidates WHERE candidate_id=?", (cid,)).fetchone() is None:
                raise InvalidDataError(f"No candidate {cid}.")

    def export(self, path: str | Path, fmt: str | None = None) -> Path:
        path = Path(path)
        fmt = (fmt or path.suffix.lstrip(".")).lower()
        df = self.list()
        if fmt == "csv":
            df.to_csv(path, index=False)
        elif fmt == "json":
            path.write_text(json.dumps(json_safe([self.get(c) for c in df["candidate_id"]]), indent=2))
        elif fmt in ("ecsv", "fits"):
            from astropy.table import Table

            t = Table.from_pandas(df.fillna({"ra": np.nan, "dec": np.nan}).astype({c: str for c in df.columns if df[c].dtype == object}))
            t.meta["ACHIRD"] = "Candidate catalogue export; statuses are workflow states, not discoveries."
            t.write(path, format="ascii.ecsv" if fmt == "ecsv" else "fits", overwrite=True)
        else:
            raise InvalidDataError(f"Unsupported export format {fmt!r} (csv, json, ecsv, fits).")
        return path


def _f(v) -> float | None:
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return v if np.isfinite(v) else None


def record_inspection(store: CandidateStore, cid: str, inspection, transition: bool = True) -> int:
    """Store an InspectionResult as evidence and (optionally) move DETECTED → SCREENED."""
    d = inspection.to_dict()
    eid = store.add_evidence(cid, "inspection", f"{d['status']} (artefact evidence {d['artefact_evidence']}): "
                             + (", ".join(inspection.codes) or "no checks fired"), d)
    if transition and store.get(cid)["status"] == S.DETECTED.value:
        store.transition(cid, S.SCREENED, "Automated artefact inspection recorded.", SOFTWARE, [eid])
    return eid


def data_kind_of(cand: dict) -> DataKind:
    return DataKind(cand["data_kind"])


def record_crossmatch(store: CandidateStore, cid: str, summary_rows: pd.DataFrame, settings: dict | None = None,
                      transition: bool = False) -> int:
    """Store one candidate's cross-match rows as evidence (optionally VALIDATED → CROSS_MATCHED)."""
    rows = json_safe(summary_rows.to_dict(orient="records"))
    statuses = sorted({r.get("status") for r in rows})
    text = "; ".join(f"{r.get('catalog')}={r.get('status')}" for r in rows)
    eid = store.add_evidence(cid, "crossmatch", text or "no catalogues", {"summary": rows, "statuses": statuses,
                                                                          "settings": json_safe(settings)})
    if transition and store.get(cid)["status"] == S.VALIDATED.value:
        store.transition(cid, S.CROSS_MATCHED, "Catalogue cross-match recorded.", SOFTWARE, [eid])
    return eid
