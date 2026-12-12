"""Matching, binomial statistics, injection-recovery and artefact inspection."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from astron.core.errors import InvalidDataError
from astron.validation.injection import InjectionConfig, run_injection_recovery
from astron.validation.inspection import inspect_candidates, inspect_position
from astron.validation.matching import match_positions
from astron.validation.statistics import clopper_pearson_interval, completeness, wilson_interval


def test_matching_is_one_to_one():
    truth = np.array([[10.0, 10.0], [10.5, 10.0], [50.0, 50.0]])
    det = np.array([[10.2, 10.0], [80.0, 80.0]])
    m = match_positions(truth, det, 2.0)
    assert m.n_matched == 1
    assert m.n_candidate_detections[0] == 1 and m.n_candidate_truths[0] == 2  # blend flagged


def test_matching_global_optimum():
    truth = np.array([[0.0, 0.0], [1.0, 0.0]])
    det = np.array([[0.9, 0.0], [1.9, 0.0]])
    m = match_positions(truth, det, 1.5)
    assert m.n_matched == 2  # greedy nearest-first would lose one


def test_matching_rejects_bad_radius():
    with pytest.raises(InvalidDataError):
        match_positions(np.zeros((1, 2)), np.zeros((1, 2)), 0)


def test_matching_scales(tmp_path):
    rng = np.random.default_rng(0)
    truth = rng.uniform(0, 4000, (5000, 2))
    det = truth + rng.normal(0, 0.3, truth.shape)
    m = match_positions(truth, det, 1.5)
    assert m.n_matched > 4900


def test_binomial_intervals():
    lo, hi = wilson_interval(8, 10)
    assert 0.49 < lo < 0.8 < hi < 0.97
    assert clopper_pearson_interval(0, 10)[0] == 0.0
    assert clopper_pearson_interval(10, 10)[1] == 1.0
    assert completeness(0, 0)["completeness"] is None
    with pytest.raises(InvalidDataError):
        wilson_interval(5, 3)


@pytest.fixture(scope="module")
def injection_report(epoch1_result):
    return run_injection_recovery(epoch1_result.observation, InjectionConfig(n_per_trial=30, n_trials=2, seed=3),
                                  baseline=epoch1_result)


def test_injection_completeness_rises_with_flux(injection_report):
    bins = [b for b in injection_report["completeness_by_flux"] if b["completeness"] is not None]
    assert bins[0]["completeness"] < bins[-1]["completeness"]
    assert bins[-1]["completeness"] >= 0.9
    assert injection_report["flux_at_50pct_completeness"] is not None


def test_injection_photometry_unbiased_at_high_snr(injection_report):
    ratio = injection_report["photometric_accuracy"]["segment_flux_over_injected"]["median_ratio"]
    assert ratio == pytest.approx(1.0, abs=0.1)
    assert abs(injection_report["positional_accuracy"]["median_dx_px"]) < 0.2


def test_injection_does_not_modify_observation(epoch1_result, injection_report):
    assert not epoch1_result.observation.science.flags.writeable
    assert injection_report["settings"]["noise_note"]


def test_inspection_flags_artefacts(epoch1_result, demo_dir):
    truth = pd.read_csv(demo_dir / "synthetic_field_epoch1_truth.csv")
    r = epoch1_result
    kw = dict(image=r.image, psf_fwhm_px=r.run_record["psf_fwhm_px_used"], rms=r.background.median_rms)
    sat = truth[truth.kind == "saturated_star"].iloc[0]
    res = inspect_position(r.observation, sat.x, sat.y, **kw)
    assert res.artefact_evidence == "STRONG" and "AST-FLAT-TOP" in res.codes
    star = truth[(truth.kind == "star") & (truth.flux.between(2000, 20000))].iloc[0]
    assert inspect_position(r.observation, star.x, star.y, **kw).artefact_evidence in ("NONE", "MODERATE")
    statuses = {i.status.value for i in inspect_candidates(r)}
    assert "REVIEW_RECOMMENDED" in statuses


def test_inspection_outside_image(epoch1_result):
    res = inspect_position(epoch1_result.observation, -50, -50)
    assert res.status.value == "INSUFFICIENT_EVIDENCE"
