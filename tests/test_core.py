"""Core: provenance, JSON, DQ dictionaries and masking, configuration."""

from __future__ import annotations

import json
import math

import numpy as np
import pytest

from achird.core import dq
from achird.core.config import analysis_config, load_config_file
from achird.core.errors import InvalidDataError
from achird.core.jsonutil import json_safe
from achird.core.provenance import sha256_bytes, sha256_file
from achird.core.vocabulary import DataKind


def test_sha256(tmp_path):
    p = tmp_path / "a.bin"
    p.write_bytes(b"achird")
    assert sha256_file(p) == (sha256_bytes(b"achird"), 6)


def test_json_safe_handles_nonfinite_and_numpy():
    out = json_safe({"a": np.float32(1.5), "b": float("nan"), "c": np.arange(3), "d": DataKind.SYNTHETIC, "e": math.inf})
    assert out == {"a": 1.5, "b": None, "c": [0, 1, 2], "d": "SYNTHETIC", "e": None}
    json.dumps(out)


def test_same_bit_means_different_things():
    # Value 16 (bit 4): Roman GW_AFFECTED_DATA, JWST OUTLIER - never interpret without a dictionary.
    r, j = dq.roman_dictionary(), dq.jwst_dictionary()
    assert r.decompose(16)["named"] == ["GW_AFFECTED_DATA"]
    assert j.decompose(16)["named"] == ["OUTLIER"]


def test_quality_mask_policies():
    d = dq.DQDictionary("T", "test", (dq.DQFlag("BAD", 1, dq.EXCLUSION), dq.DQFlag("SAT", 2, dq.EXPOSURE_CONDITION),
                                       dq.DQFlag("LOWQE", 4, dq.DETECTOR_REFERENCE)), frozenset({"BAD"}))
    sci = np.ones((1, 5))
    sci[0, 4] = np.nan
    plane = np.array([[0, 1, 2, 4, 0]])
    assert dq.quality_mask(sci, plane, d, "DEFAULT").tolist() == [[False, True, False, False, True]]
    assert dq.quality_mask(sci, plane, d, "EXCLUDE_NONZERO").tolist() == [[False, True, True, True, True]]
    assert dq.quality_mask(sci, plane, d, "INCLUDE_ALL").tolist() == [[False, False, False, False, True]]
    unknown = np.array([[8, 0, 0, 0, 0]])
    assert dq.quality_mask(sci, unknown, d, "DEFAULT")[0, 0]  # undocumented bits are excluded
    assert dq.quality_mask(sci, plane, None, "DEFAULT")[0, 1]  # no dictionary: nonzero excluded


def test_missing_dq_is_not_zero():
    sci = np.ones((3, 3))
    assert not dq.quality_mask(sci, None, None, "DEFAULT").any()
    assert dq.applied_policy("DEFAULT", False, None) == "NO_DQ_ARRAY"


def test_tess_quality_default_excludes_desat():
    d = dq.tess_quality_dictionary()
    assert "DESAT" in d.default_exclude or any("DESAT" in n for n in d.default_exclude)


def test_config_file_rejects_unknown_and_secret_keys(tmp_path):
    good = tmp_path / "a.json"
    good.write_text(json.dumps({"threshold_sigma": 4.0, "anomaly": {"top_n": 10}}))
    cfg = analysis_config(load_config_file(good))
    assert cfg.threshold_sigma == 4.0 and cfg.anomaly.top_n == 10
    with pytest.raises(InvalidDataError):
        analysis_config({"treshold_sigma": 4})
    secret = tmp_path / "b.yaml"
    secret.write_text("mast_token: abc\n")
    with pytest.raises(InvalidDataError):
        load_config_file(secret)


def test_old_name_of_the_software_still_works(tmp_path, monkeypatch):
    """The command, the candidate database and the cache setting from before the software was renamed."""
    from importlib.metadata import distribution

    from achird.candidates.store import _is_human
    from achird.cli import _default_db
    from achird.crossmatch.services import cache_dir

    commands = {e.name: e.value for e in distribution("achird").entry_points}
    assert commands["achird"] == commands["astron"] == "achird.cli:main"
    monkeypatch.chdir(tmp_path)
    assert _default_db() == "achird_candidates.db"
    (tmp_path / "astron_candidates.db").touch()
    assert _default_db() == "astron_candidates.db"
    (tmp_path / "achird_candidates.db").touch()
    assert _default_db() == "achird_candidates.db"
    monkeypatch.delenv("ACHIRD_CACHE_DIR", raising=False)
    monkeypatch.setenv("ASTRON_CACHE_DIR", str(tmp_path / "old"))
    assert cache_dir() == tmp_path / "old" / "catalogs"
    assert not _is_human("astron") and not _is_human("achird") and _is_human("Emil")
