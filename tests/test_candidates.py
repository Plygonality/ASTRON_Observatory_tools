"""Candidate catalogue: stable IDs, enforced workflow, integrity guards, no deletion."""

from __future__ import annotations

import sqlite3

import pandas as pd
import pytest
from astropy import units as u
from astropy.table import Table

from achird.candidates import CandidateStore, candidate_id, designation, record_crossmatch, record_inspection
from achird.core.errors import CandidateStateError, InvalidDataError, ScientificGuardError
from achird.validation.inspection import inspect_candidates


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
    assert designation(150.0, 2.0).startswith("ACHIRD-CAND J100000.00+0200")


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


@pytest.fixture
def empty(tmp_path):
    return CandidateStore(tmp_path / "empty.db")


def _find(**k):
    from achird.candidates import Find

    return Find(**{"key": "pulse:1.000", "reason": "Short pulse", "data_kind": "UNVERIFIED", "source_file": "beam.fil", "source_sha256": "ab" * 32, **k})


def test_finds_of_other_tools(empty):
    a, b = _find(ra=150.1, dec=2.2, snr=8.0, observatory="WSRT", evidence=[("other", "1 check failed", {"n": 1})]), _find(key="pulse:2.000", snr=float("nan"))
    done = empty.add([a, b], "Achird Radio", "run 1")
    assert [n for _, n in done] == [True, True] and done[0][0] == a.candidate_id != b.candidate_id
    c = empty.get(a.candidate_id)
    assert (c["status"], c["scientific_class"], c["data_kind"], c["observatory"]) == ("DETECTED", "DETECTED_SIGNAL", "UNVERIFIED", "WSRT")
    assert c["designation"].startswith("ACHIRD-CAND J1000") and c["transitions"][0]["reason"] == "Selected by Achird Radio."
    c = empty.get(b.candidate_id)
    assert c["designation"] is None and c["ra"] is None and c["snr"] is None
    # the same run again changes nothing; another run adds a detection, with its evidence, to the same candidate
    assert empty.add([a, b], "Achird Radio", "run 1") == [(a.candidate_id, False), (b.candidate_id, False)]
    assert empty.add([a], "Achird Radio", "run 2") == [(a.candidate_id, False)]
    c = empty.get(a.candidate_id)
    assert len(empty.list()) == 2 and [d["run_id"] for d in c["detections"]] == ["run 1", "run 2"] and len(c["evidence"]) == 2


@pytest.mark.parametrize("wrong", [{"ra": 150.0}, {"ra": 400.0, "dec": 0.0}, {"data_kind": "REAL"}, {"reason": " "}, {"key": ""}, {"evidence": [("proof", "x", None)]}])
def test_a_wrong_find_adds_nothing(empty, wrong):
    with pytest.raises(InvalidDataError):
        empty.add([_find(), _find(**{"key": "other", **wrong})], "test", "run")
    assert empty.list().empty


def test_checks_of_a_workflow_do_not_validate_a_candidate(empty):
    (cid, _), = empty.add([_find(evidence=[("other", "All checks passed", {})])], "Achird Radio", "run")
    with pytest.raises(CandidateStateError):
        empty.transition(cid, "SCREENED", "checks passed", "software", [empty.get(cid)["evidence"][0]["id"]])


def test_the_names_of_the_software_are_not_people(empty):
    from achird.candidates.classification import is_human

    assert not any(map(is_human, ("software", "ACHIRD", "astron", " ", ""))) and is_human("Emil van Dam")


def test_rows_of_a_table(tmp_path, empty):
    import json

    from achird.candidates import from_table

    t = Table({"RA": [10.0, 11.0, 12.0], "Dec": [1.0, 2.0, 3.0], "alpha": [-0.7, -1.5, -1.8], "upper_limit": [False, True, False]})
    t.write(tmp_path / "a.ecsv")
    f, = from_table(tmp_path / "a.ecsv", "Steep spectrum", "alpha < -1.3 and not upper_limit", observatory="LOFAR")
    assert (f.ra, f.dec, f.data_kind, f.observatory, f.row["alpha"]) == (12.0, 3.0, "UNVERIFIED", "LOFAR", -1.8)
    empty.add([f], "hand", "x")
    # hours are converted, and a table that is marked or stored as synthetic stays synthetic
    t["RA"] = [1.0, 2.0, 3.0] * u.hourangle
    t.meta["data_kind"] = "SYNTHETIC"
    t.write(tmp_path / "b.ecsv")
    g = from_table(tmp_path / "b.ecsv", "All")
    assert [round(x.ra, 6) for x in g] == [15.0, 30.0, 45.0] and {str(x.data_kind) for x in g} == {"SYNTHETIC"}
    (tmp_path / "run").mkdir()
    (tmp_path / "run/step.run.json").write_text(json.dumps({"data_kind": "SYNTHETIC"}))
    pd.DataFrame({"ra": [1.0], "dec": [2.0]}).to_csv(tmp_path / "run/c.csv", index=False)
    assert from_table(tmp_path / "run/c.csv", "All")[0].data_kind == "SYNTHETIC"
    with pytest.raises(InvalidDataError, match="columns"):
        from_table(tmp_path / "a.ecsv", "x", "beta > 1")
    with pytest.raises(InvalidDataError, match="no columns 'lon'"):
        from_table(tmp_path / "a.ecsv", "x", ra="lon")
    pd.DataFrame({"ra": [1.0, None], "dec": [2.0, 3.0]}).to_csv(tmp_path / "d.csv", index=False)
    with pytest.raises(InvalidDataError, match="1 of the 2 rows"):
        from_table(tmp_path / "d.csv", "x")


def test_one_database_for_all_tools(tmp_path, monkeypatch):
    from pathlib import Path

    from achird.candidates import default_db, run_db, shared_db

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(Path, "home", lambda: tmp_path / "home")
    monkeypatch.delenv("ACHIRD_DB")
    everywhere = str(tmp_path / "home" / ".achird" / "candidates.db")
    assert default_db() == shared_db() == run_db("runs/a", simulated=False) == everywhere
    assert Path(run_db("runs/a", simulated=True)) == Path("runs/a/achird_candidates.db")
    # a database that an earlier version made in this folder is still used, also under the first name of the software
    for name in ("astron_candidates.db", "achird_candidates.db"):
        CandidateStore(name)
        assert default_db() == name and shared_db() == everywhere
    monkeypatch.setenv("ACHIRD_DB", str(tmp_path / "all.db"))
    assert default_db() == shared_db() == str(tmp_path / "all.db")
