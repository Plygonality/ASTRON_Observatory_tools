from __future__ import annotations

import numpy as np
import pytest

from achird_radio.core.errors import ConvergenceError, InvalidDataError
from achird_radio.multiwavelength.sed import radio_luminosity
from achird_radio.statistics import bayes, ml, populations, resample


def test_bootstrap_coverage_and_permutation():
    r = np.random.default_rng(0)
    hit = 0
    for k in range(200):
        b = resample.bootstrap(r.normal(1, 2, 60), np.mean, 400, seed=k)
        hit += b["low"] <= 1 <= b["high"]
    assert hit / 200 > 0.88
    assert resample.permutation_test(r.normal(0, 1, 50), r.normal(1.5, 1, 50), n=999) == pytest.approx(1e-3)
    p = [resample.permutation_test(r.normal(size=20), r.normal(size=20), n=199, seed=k) for k in range(200)]
    assert np.mean(np.array(p) <= 0.1) < 0.18


def test_false_discovery_rate():
    r = np.random.default_rng(0)
    fdr = []
    for _ in range(100):
        p = r.uniform(size=1000)
        p[:50] = r.uniform(0, 1e-5, 50)
        s = resample.benjamini_hochberg(p, 0.1)
        fdr.append(s[50:].sum() / max(1, s.sum()))
        assert s[:50].all()
    assert np.mean(fdr) < 0.12
    assert not resample.benjamini_hochberg(np.array([np.nan, np.nan])).any()


def test_poisson_intervals_match_published_values():
    lo, hi = populations.poisson_interval(np.array([0, 1, 10]), 0.6827)
    assert hi == pytest.approx([1.841, 3.300, 14.27], rel=2e-3) and lo[1:] == pytest.approx([0.173, 6.891], rel=3e-3)  # Gehrels (1986), 1 sigma


def test_source_counts_recover_the_input():
    r = np.random.default_rng(0)
    # Euclidean slope -2.5: the normalised counts are constant
    s = 1e-3 * (1 - r.random(40000)) ** (-1 / 1.5)
    rms = np.r_[np.full(500, 1e-4), np.full(500, 4e-4)]  # half of the field is four times noisier
    half = r.random(len(s)) < 0.5
    seen = np.where(half, s > 5e-4, s > 2e-3)
    area = populations.visibility_area(rms, 3600**2 / 1000 * 10.0)  # 10 deg² in total
    assert area(np.array([1e-3, 1.0])) == pytest.approx([5.0, 10.0])
    t = populations.source_counts(s[seen], area, np.geomspace(1e-3, 0.1, 9))
    sr = 10 * (np.pi / 180) ** 2
    want = 40000 * 1.5 * (1e-3) ** 1.5 / sr
    mid = (t["flux_hi"] ** -1.5 - t["flux_lo"] ** -1.5) / (-1.5 * (t["flux_hi"] - t["flux_lo"])) * t["flux"] ** 2.5  # finite bin width
    pull = (t["counts"] - want * mid) / np.maximum(t["e_plus"], t["e_minus"])
    assert np.abs(np.asarray(pull)).max() < 3.5
    low = populations.source_counts(s[seen], area, np.geomspace(1e-3, 0.1, 9), completeness=lambda x: np.full(np.shape(x), 0.2))
    assert np.isnan(low["counts"]).all()


def test_luminosity_function_of_a_uniform_universe():
    from astropy.cosmology import Planck18

    r = np.random.default_rng(0)
    zz = np.linspace(1e-3, 0.3, 3000)
    vol = Planck18.comoving_volume(zz).value * 100 / 41252.96
    n = 60000
    z = np.interp(r.uniform(vol[0], vol[-1], n), vol, zz)
    lum = 10 ** r.uniform(22, 25, n)
    s = lum / radio_luminosity(1.0, 144e6, 144e6, -0.7, z)
    k = s > 5e-3
    t = populations.luminosity_function(lum[k], z[k], 5e-3, 144e6, 144e6, -0.7, 100.0, (1e-3, 0.3), np.linspace(22, 25, 7))
    want = n / 3 / (vol[-1] - vol[0])
    good = np.asarray(t["n"]) > 30
    assert good.sum() >= 4 and np.abs((t["phi"][good] - want) / t["e_weights"][good]).max() < 4
    assert np.mean(t["v_over_vmax"][good]) == pytest.approx(0.5, abs=0.04)


def test_kaplan_meier_median_with_random_limits():
    r = np.random.default_rng(0)
    med = []
    for _ in range(60):
        x = r.normal(10, 2, 400)
        lim = r.normal(9, 2, 400)
        t = populations.kaplan_meier(np.maximum(x, lim), x < lim)
        med.append(populations.km_median(t))
    assert np.mean(med) == pytest.approx(10, abs=0.1) and np.std(med) < 0.3
    t = populations.kaplan_meier(np.array([1.0, 2, 3, 4]), np.zeros(4, bool))
    assert t["cdf"].tolist() == [0.25, 0.5, 0.75, 1.0]
    assert np.isnan(populations.km_median(populations.kaplan_meier(np.array([5.0, 6, 1, 1, 1, 1]), np.array([0, 0, 1, 1, 1, 1], bool))))


def test_line_fit_with_scatter_and_limits():
    r = np.random.default_rng(1)
    x = r.uniform(0, 10, 80)
    y = 1.5 * x + 2 + r.normal(0, 0.8, 80)
    ey = np.full(80, 0.4)
    obs = y + ey * r.normal(size=80)
    lim = obs < 6
    p = bayes.fit_line(x, np.where(lim, 6, obs), 0.0, ey, upper_limit=lim, seed=1)
    s = p.summary()
    for name, true in (("slope", 1.5), ("scatter", 0.8)):
        row = s[list(s["parameter"]).index(name)]
        assert abs(row["median"] - true) < 3.5 * max(row["minus"], row["plus"])
    assert s.meta["n_independent"] > 500 and 0.2 < p.acceptance < 0.8
    naive = np.polyfit(x[~lim], obs[~lim], 1)[0]
    assert abs(s["median"][0] - 1.5) < abs(naive - 1.5) + 0.05
    with pytest.raises(InvalidDataError, match="bias"):
        bayes.fit_line(x, y, 5.0, 0.1)


def test_unconverged_chain_is_an_error():
    pr = {"a": bayes.Uniform(-5, 5), "b": bayes.Normal(0, 1)}
    with pytest.raises(ConvergenceError):
        bayes.sample(lambda t: -0.5 * np.sum(t**2), pr, max_steps=100, check_every=50)
    p = bayes.sample(lambda t: -0.5 * np.sum(t**2), pr)
    assert p.samples.std(0) == pytest.approx([1, np.sqrt(0.5)], rel=0.06)


def test_classifier_validation_is_honest():
    r = np.random.default_rng(0)
    n = 900
    g = r.integers(0, 15, n)
    y = np.where(r.random(n) < 0.5, "agn", "sfg")
    x = r.normal(size=(n, 3)) + (y == "agn")[:, None] * [1.5, 0.5, 0.0]
    m = ml.train(x, y, g, ("alpha", "q", "noise"), n_trees=100)
    v = m.validation
    assert 0.7 < v.balanced_accuracy < 0.88 and v.skill > 0.2 and v.calibration_error < 0.08
    assert m.importance["alpha"] > m.importance["noise"] + 0.05
    p = m.predict(np.array([[1.5, 0.5, 0.0], [40.0, -30.0, 20.0], [np.nan, 0, 0]]))
    assert p["class"].tolist()[1:] == ["unknown", "unknown"] and p["in_domain"].tolist() == [True, False, False]
    # labels that carry no information must score like guessing
    useless = ml.train(x, r.permutation(y), g, ("alpha", "q", "noise"), n_trees=60).validation
    assert abs(useless.balanced_accuracy - 0.5) < 0.08 and useless.skill < 0.05
    with pytest.raises(InvalidDataError, match="missing values"):
        ml.train(np.where(x > 3, np.nan, x), y, g, ("a", "b", "c"))
