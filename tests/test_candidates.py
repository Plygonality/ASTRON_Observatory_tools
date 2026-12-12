"""Candidate catalogue: stable IDs, enforced workflow, integrity guards, no deletion."""

from __future__ import annotations

import sqlite3

import pandas as pd
import pytest

from astron.candidates import CandidateStore, candidate_id, designation, record_crossmatch, record_inspection
from astron.core.errors import CandidateStateError, ScientificGuardError
from astron.validation.inspection import inspect_candidates


@pytest.fixture
def store(tmp_path, epoch1_result):
    s = CandidateStore(tmp_path / "c.db")
    ids = s.add_from_analysis(epoch1_result)
    for cid, ins in zip(ids, inspect_candidates(epoch1_result)):
        record_inspection(s, cid, ins)
    return s


def _force_kind(store, kind):
    with sqlite3.connect(store.path) as con:
        con.execute("UPDATE candidates SET data_kind=?", (kind,))


def test_ids_are_stable_and_not_duplicated(store, epoch1_result):
    n = len(store.list())
    again = store.add_from_analysis(epoch1_result)
    assert len(store.list()) == n
    assert all(len(store.get(c)["detections"]) == 2 for c in again)
    assert candidate_id("abc", 10.2, 20.2) == candidate_id("abc", 10.1, 20.1)
    assert designation(150.0, 2.0).startswith("ASTRON-CAND J100000.00+0200")


def test_selection_reasons_are_stored(store, epoch1_result):
    stored = {c["candidate_id"]: c for c in (store.get(i) for i in store.list()["candidate_id"])}
    assert stored and all(c["selection_reason"] for c in stored.values())


def test_rows_cannot_be_deleted(store):
    for table in ("candidates", "transitions", "evidence"):
        with pytest.raises(sqlite3.DatabaseError), sqlite3.connect(store.path) as con:
            con.execute(f"DELETE FROM {table}")


def test_transition_rules(store):
    cid = store.list()["candidate_id"].iloc[0]
    with pytest.raises(CandidateStateError):
        store.transition(cid, "PUBLICATION_READY", "skip", "Emil")
    with pytest.raises(CandidateStateError):
        store.transition(cid, "VALIDATED", "", "software")
    with pytest.raises(CandidateStateError):
        store.transition(cid, "VALIDATED", "no evidence")


def test_flagged_candidate_needs_manual_review(store):
    df = store.list()
    flagged = [c for c in df["candidate_id"] if store.get(c)["evidence"][0]["payload"]["artefact_evidence"] != "NONE"]
    cid = flagged[0]
    ev = store.get(cid)["evidence"][0]["id"]
    with pytest.raises(CandidateStateError):
        store.transition(cid, "VALIDATED", "auto", "software", [ev])
    review = store.add_evidence(cid, "manual_review", "Looked at cutout; keep for testing.", actor="Emil")
    store.transition(cid, "VALIDATED", "reviewed", "Emil", [ev, review])
    assert store.get(cid)["status"] == "VALIDATED"


def test_full_workflow_needs_distinct_independent_reviewer(store):
    _force_kind(store, "OBSERVATION")
    cid = store.list()["candidate_id"].iloc[0]
    ev = store.get(cid)["evidence"][0]["id"]
    rv = store.add_evidence(cid, "manual_review", "ok", actor="Emil")
    store.transition(cid, "VALIDATED", "validated", "Emil", [ev, rv])
    xm = record_crossmatch(store, cid, pd.DataFrame([{"catalog": "gaia_dr3", "status": "NO_MATCH"}]))
    store.transition(cid, "CROSS_MATCHED", "xm", "software", [xm])
    with pytest.raises(CandidateStateError):
        store.transition(cid, "INVESTIGATED", "inv", "software", [rv])
    store.transition(cid, "INVESTIGATED", "inv", "Emil", [rv])
    own = store.add_evidence(cid, "independent_review", "self-review", actor="Emil")
    with pytest.raises(CandidateStateError):
        store.transition(cid, "INDEPENDENTLY_REVIEWED", "self", "Emil", [own])
    other = store.add_evidence(cid, "independent_review", "independent check", actor="Reviewer B")
    store.transition(cid, "INDEPENDENTLY_REVIEWED", "independent", "Reviewer B", [other])
    hist = store.history(cid)
    assert list(hist["to_status"]) == ["DETECTED", "SCREENED", "VALIDATED", "CROSS_MATCHED", "INVESTIGATED", "INDEPENDENTLY_REVIEWED"]


def test_classification_guards(store):
    cid = store.list()["candidate_id"].iloc[0]
    # synthetic data can never be uncatalogued / interesting / confirmed
    xm = record_crossmatch(store, cid, pd.DataFrame([{"catalog": "gaia_dr3", "status": "NO_MATCH"}]))
    with pytest.raises(ScientificGuardError):
        store.classify(cid, "UNCATALOGUED_CANDIDATE", "x", "software", [xm])
    _force_kind(store, "OBSERVATION")
    with pytest.raises(ScientificGuardError):  # status too low
        store.classify(cid, "UNCATALOGUED_CANDIDATE", "x", "software", [xm])
    with pytest.raises(ScientificGuardError):
        store.classify(cid, "CONFIRMED_DISCOVERY", "x", "Emil", [xm])
    with pytest.raises(ScientificGuardError):
        store.classify(cid, "POTENTIALLY_INTERESTING_ASTROPHYSICAL_CANDIDATE", "x", "software")
    matched = record_crossmatch(store, cid, pd.DataFrame([{"catalog": "gaia_dr3", "status": "MATCHED"}]))
    store.classify(cid, "KNOWN_ASTRONOMICAL_OBJECT", "Gaia counterpart within 3 sigma", "software", [matched])
    assert store.get(cid)["scientific_class"] == "KNOWN_ASTRONOMICAL_OBJECT"


def test_uncatalogued_requires_no_failed_queries(store):
    _force_kind(store, "OBSERVATION")
    cid = store.list()["candidate_id"].iloc[1]
    ev = store.get(cid)["evidence"][0]["id"]
    rv = store.add_evidence(cid, "manual_review", "ok", actor="Emil")
    store.transition(cid, "VALIDATED", "v", "Emil", [ev, rv])
    bad = record_crossmatch(store, cid, pd.DataFrame([{"catalog": "gaia_dr3", "status": "NO_MATCH"},
                                                      {"catalog": "simbad", "status": "QUERY_FAILED"}]))
    with pytest.raises(ScientificGuardError):
        store.classify(cid, "UNCATALOGUED_CANDIDATE", "x", "software", [bad])
    good = record_crossmatch(store, cid, pd.DataFrame([{"catalog": "gaia_dr3", "status": "NO_MATCH"},
                                                       {"catalog": "ps1", "status": "NOT_COVERED"}]))
    store.classify(cid, "UNCATALOGUED_CANDIDATE", "No counterpart in Gaia DR3 within 3 sigma", "software", [good])


def test_rejected_are_kept_and_exports(store, tmp_path):
    cid = store.list()["candidate_id"].iloc[0]
    store.transition(cid, "REJECTED", "cosmic ray", "Emil")
    assert cid in set(store.list()["candidate_id"])
    assert cid not in set(store.list(include_rejected=False)["candidate_id"])
    for ext in ("csv", "json", "ecsv", "fits"):
        assert store.export(tmp_path / f"cands.{ext}").exists()
    with pytest.raises(CandidateStateError):
        store.transition(cid, "DETECTED", "reopen", "software")
    store.transition(cid, "DETECTED", "reopen after re-check", "Emil")
