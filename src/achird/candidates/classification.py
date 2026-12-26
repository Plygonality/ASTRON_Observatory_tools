"""Guards on scientific classification (integrity rules).

The ladder in :class:`~achird.core.vocabulary.ScientificClass` is enforced here:

=============================================  ====================================================
Class                                          Requirement
=============================================  ====================================================
DETECTED_SIGNAL                                none
TECHNICALLY_VALIDATED_CANDIDATE                status ≥ VALIDATED
KNOWN_ASTRONOMICAL_OBJECT                      crossmatch evidence with a MATCHED catalogue
UNUSUAL_KNOWN_OBJECT                           as KNOWN + named person + investigation evidence
UNCATALOGUED_CANDIDATE                         crossmatch evidence: ≥1 COVERED catalogue queried,
                                               no MATCHED/AMBIGUOUS, no QUERY_FAILED; status ≥ VALIDATED
POTENTIALLY_INTERESTING_ASTROPHYSICAL_         named person; status ≥ INVESTIGATED
CANDIDATE
INDEPENDENTLY_VERIFIED_FINDING                 status ≥ INDEPENDENTLY_REVIEWED; independent_review evidence
CONFIRMED_DISCOVERY                            status PUBLICATION_READY; independent_review AND
                                               external_reference evidence; named person
=============================================  ====================================================

Synthetic and simulated data cannot rise above TECHNICALLY_VALIDATED_CANDIDATE:
their coordinates and catalogues are not the sky. UNVERIFIED data cannot rise
above POTENTIALLY_INTERESTING until its provenance is established (download it
through ACHIRD, or record the acquisition).
"""

from __future__ import annotations

from achird.core.errors import ScientificGuardError
from achird.core.vocabulary import CandidateStatus as S
from achird.core.vocabulary import DataKind
from achird.core.vocabulary import ScientificClass as C

ORDER = [S.DETECTED, S.SCREENED, S.VALIDATED, S.CROSS_MATCHED, S.INVESTIGATED,
         S.INDEPENDENTLY_REVIEWED, S.PUBLICATION_READY]
CLASS_ORDER = list(C)
SOFTWARE_MAX = {C.DETECTED_SIGNAL, C.TECHNICALLY_VALIDATED_CANDIDATE, C.KNOWN_ASTRONOMICAL_OBJECT, C.UNCATALOGUED_CANDIDATE}


def _at_least(status: str, minimum: S) -> bool:
    s = S(status)
    return s in ORDER and ORDER.index(s) >= ORDER.index(minimum)


def is_human(actor: str) -> bool:
    """Whether an actor is taken as a named person. The names of the software, old and new, are not."""
    return bool(actor) and actor.strip().lower() not in ("software", "achird", "astron", "")


def check_classification(cand: dict, cls: C, actor: str, evidence_ids: list[int]) -> None:
    evidence = {e["id"]: e for e in cand["evidence"]}
    bad = [i for i in evidence_ids if i not in evidence]
    if bad:
        raise ScientificGuardError(f"Evidence {bad} does not belong to {cand['candidate_id']}.")
    cited = [evidence[i] for i in evidence_ids]
    kinds = {e["kind"] for e in cited}
    status = cand["status"]
    kind = DataKind(cand["data_kind"])

    def fail(msg):
        raise ScientificGuardError(f"{cls.value} refused for {cand['candidate_id']}: {msg}")

    if status in (S.REJECTED.value,) and cls != C.DETECTED_SIGNAL:
        fail("candidate is REJECTED.")
    if kind in (DataKind.SYNTHETIC, DataKind.SIMULATION) and CLASS_ORDER.index(cls) > CLASS_ORDER.index(C.TECHNICALLY_VALIDATED_CANDIDATE):
        fail(f"data kind is {kind.value}; synthetic/simulated data cannot support claims about the sky.")
    if kind == DataKind.UNVERIFIED and CLASS_ORDER.index(cls) > CLASS_ORDER.index(C.POTENTIALLY_INTERESTING_ASTROPHYSICAL_CANDIDATE):
        fail("data provenance is UNVERIFIED; establish that it is an archive observation first.")
    if cls not in SOFTWARE_MAX and not is_human(actor):
        fail("this class must be assigned by a named person.")

    if cls == C.DETECTED_SIGNAL:
        return
    if cls == C.TECHNICALLY_VALIDATED_CANDIDATE:
        if not _at_least(status, S.VALIDATED):
            fail(f"status must be at least VALIDATED (is {status}).")
        return
    if cls in (C.KNOWN_ASTRONOMICAL_OBJECT, C.UNUSUAL_KNOWN_OBJECT):
        xm = [e for e in cited if e["kind"] == "crossmatch"]
        if not any(_statuses(e) & {"MATCHED"} for e in xm):
            fail("needs cited crossmatch evidence containing a MATCHED catalogue.")
        if cls == C.UNUSUAL_KNOWN_OBJECT and not kinds & {"manual_review", "multiwavelength", "time_domain", "spectroscopy"}:
            fail("needs investigation evidence explaining what is unusual.")
        return
    if cls == C.UNCATALOGUED_CANDIDATE:
        if not _at_least(status, S.VALIDATED):
            fail(f"status must be at least VALIDATED (is {status}).")
        xm = [e for e in cited if e["kind"] == "crossmatch"]
        if not xm:
            fail("needs cited crossmatch evidence.")
        st = set().union(*(_statuses(e) for e in xm))
        if st & {"MATCHED", "AMBIGUOUS"}:
            fail("a catalogue counterpart (MATCHED/AMBIGUOUS) exists.")
        if "QUERY_FAILED" in st:
            fail("at least one catalogue query failed; re-run it.")
        if "NO_MATCH" not in st:
            fail("no covering catalogue returned NO_MATCH (only NOT_COVERED/NO_COORDINATES).")
        return
    if cls == C.POTENTIALLY_INTERESTING_ASTROPHYSICAL_CANDIDATE:
        if not _at_least(status, S.INVESTIGATED):
            fail(f"status must be at least INVESTIGATED (is {status}).")
        return
    if cls == C.INDEPENDENTLY_VERIFIED_FINDING:
        if not _at_least(status, S.INDEPENDENTLY_REVIEWED):
            fail(f"status must be at least INDEPENDENTLY_REVIEWED (is {status}).")
        if "independent_review" not in kinds:
            fail("needs cited independent_review evidence.")
        return
    if cls == C.CONFIRMED_DISCOVERY:
        if status != S.PUBLICATION_READY.value:
            fail(f"status must be PUBLICATION_READY (is {status}).")
        if not {"independent_review", "external_reference"} <= kinds:
            fail("needs cited independent_review AND external_reference evidence (e.g. a refereed paper or community report).")
        return


def _statuses(evidence: dict) -> set[str]:
    p = evidence.get("payload") or {}
    rows = p.get("summary") if isinstance(p, dict) else None
    if isinstance(rows, list):
        return {r.get("status") for r in rows if isinstance(r, dict)}
    if isinstance(p, dict) and "statuses" in p:
        return set(p["statuses"])
    return set()
