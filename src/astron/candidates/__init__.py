"""Persistent candidate catalogue with an enforced, audited workflow."""

from astron.candidates.classification import check_classification
from astron.candidates.store import (
    EVIDENCE_KINDS,
    TRANSITION_RULES,
    CandidateStore,
    candidate_id,
    designation,
    record_crossmatch,
    record_inspection,
)

__all__ = ["CandidateStore", "EVIDENCE_KINDS", "TRANSITION_RULES", "candidate_id", "designation",
           "record_crossmatch", "record_inspection", "check_classification"]
