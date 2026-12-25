from __future__ import annotations

import numpy as np
import pytest
from astropy.cosmology import FlatLambdaCDM
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import make_wcs
from achird_radio.multiwavelength import astrometry, crossid, forced, sed
from achird_radio.source_finding.gaussfit import model_image
from test_source_finding import grid_positions, noise_image, table


def test_forced_photometry_is_unbiased_with_correct_errors():
    pulls = []
    for seed in range(6):
        img = noise_image(seed=seed)
        ra, dec = grid_positions(img, 48, jitter=seed)
        img.data = img.data + model_image(table(ra, dec, np.full(len(ra), 5e-4)), img)  # half a sigma each: far below detection
        f, e = forced.forced_peak(img, ra, dec, np.full(img.data.shape, 1e-3))
        pulls.append((f - 5e-4) / e)
    p = np.concatenate(pulls)
    assert abs(p.mean()) < 4 / np.sqrt(len(p)) and p.std() == pytest.approx(1, abs=0.08)
    f, e = forced.forced_peak(img, [190.0], [45.0])
    assert np.isnan(f[0]) and np.isnan(e[0])
    t = forced.detections_and_limits([5.0, -1.0], [1.0, 1.0])
    assert t["detected"].tolist() == [True, False] and t["limit"][1] == 3.0


def test_aperture_photometry():
    r = np.random.default_rng(0)
    w = make_wcs(10.0, 5.0, 300, 0.1, "TAN")
    y, x = np.mgrid[:300, :300]
    d = 2.0 + 0.1 * r.normal(size=(300, 300)) + 50 * np.exp(-0.5 * ((x - 150) ** 2 + (y - 150) ** 2) / 3**2)
    ra, dec = w.pixel_to_world_values([150, 2], [150, 150])
    t = forced.aperture(d, w, ra, dec, 1.5, (2.5, 5.0))
    assert t["flux"][0] == pytest.approx(50 * 2 * np.pi * 9, abs=5 * t["e_flux"][0]) and np.isnan(t["flux"][1])
    with pytest.raises(InvalidDataError, match="unknown"):
        forced.aperture(d, w, ra, dec, 1.5)


def sky(n_radio=1500, q0=0.75, seed=0, density=30.0):
    """Radio sources of which 75 % have a counterpart in a simulated optical catalogue with magnitude-dependent density (per square arcmin)."""
    r = np.random.default_rng(seed)
    side = 1.0
    ra, dec = 150 + r.uniform(0, side, n_radio) / np.cos(np.radians(2)), 2 + r.uniform(-side / 2, side / 2, n_radio)
    e = r.uniform(0.2, 0.7, n_radio)
    has = r.random(n_radio) < q0
    nb = int(density * 3600 * side**2)
    mb = 26 - r.exponential(1.4, nb)
    ob = np.c_[150 + r.uniform(0, side, nb) / np.cos(np.radians(2)), 2 + r.uniform(-side / 2, side / 2, nb), mb]
    k = np.nonzero(has)[0]
    s = np.hypot(e[k], 0.3)
    oc = np.c_[ra[k] + s * r.normal(size=len(k)) / 3600 / np.cos(np.radians(2)), dec[k] + s * r.normal(size=len(k)) / 3600, np.clip(r.normal(20.5, 1.5, len(k)), 14, 26)]
    o = np.r_[oc, ob]
    true = np.full(n_radio, -1)
    true[k] = np.arange(len(k))
    return Table({"ra": ra, "dec": dec, "e_ra": e, "e_dec": e}), Table({"ra": o[:, 0], "dec": o[:, 1], "mag": o[:, 2]}), true


def test_likelihood_ratio_is_calibrated():
    radio, opt, true = sky()
    r = crossid.identify(radio, opt, "mag", sigma_extra_arcsec=0.3)
    print(r)
    assert r.q0 == pytest.approx(0.75, abs=0.05)
    got = np.asarray(r.best["index_b"])
    ok = got >= 0
    assert np.mean(got[ok] == true[ok]) == pytest.approx(r.reliability, abs=0.03) and r.reliability > 0.9
    assert np.sum((got == true) & ok) / np.sum(true >= 0) == pytest.approx(r.completeness, abs=0.04)
    # random positions predict the false identifications of sources without a counterpart, without using the likelihood ratios of the real ones
    assert np.mean(ok[true < 0]) == pytest.approx(r.random_rate, abs=0.03) and r.random_rate > 0
    # the reliabilities themselves are probabilities
    c = r.candidates
    rel, hit = np.asarray(c["reliability"]), np.asarray(c["index_b"]) == true[np.asarray(c["index_a"])]
    for lo, hi in ((0.1, 0.5), (0.5, 0.9), (0.9, 1.0)):
        k = (rel >= lo) & (rel < hi)
        assert hit[k].mean() == pytest.approx(rel[k].mean(), abs=max(0.08, 4 * np.sqrt(0.25 / k.sum())))


def test_likelihood_ratio_without_counterparts():
    radio, opt, _ = sky(q0=0.0, seed=2)
    try:
        r = crossid.identify(radio, opt, "mag")
    except InvalidDataError as exc:
        assert "excess" in str(exc)
    else:
        assert r.q0 < 0.08


def test_astrometric_offset():
    radio, opt, _ = sky(seed=3, density=3.0)
    opt["ra"] += 0.5 / 3600 / np.cos(np.radians(2))
    opt["dec"] -= 0.3 / 3600
    o = astrometry.offset(radio, opt, 3.0)
    assert o.dra == pytest.approx(0.5, abs=5 * o.e_dra) and o.ddec == pytest.approx(-0.3, abs=5 * o.e_ddec) and o.e_dra < 0.05
    fixed = astrometry.offset(astrometry.apply(radio, o), opt, 3.0)
    assert abs(fixed.dra) < 0.05 and abs(fixed.ddec) < 0.05


def test_sed_fits_recover_parameters_and_errors():
    r = np.random.default_rng(0)
    nu = np.array([54, 144, 400, 887, 1400, 3000, 6000]) * 1e6
    true = sed.power_law(nu, -2.0, -0.75)
    e = 0.05 * true
    f = [sed.fit("power_law", nu, true + e * r.normal(size=7), e) for _ in range(60)]
    p, er = np.array([x.params for x in f]), np.array([x.errors for x in f])
    assert np.abs(((p - [-2.0, -0.75]) / er).std(0) - 1).max() < 0.3
    ab = sed.absorbed_power_law(nu, -2.0, -0.8, 8.0)
    fits_ = [sed.fit(m, nu, ab * (1 + 0.02 * r.normal(size=7)), 0.02 * ab) for m in ("power_law", "absorbed_power_law")]
    assert fits_[1].bic < fits_[0].bic - 10 and fits_[1].params[2] == pytest.approx(8.0, abs=0.05)


def test_upper_limits_enter_the_likelihood():
    nu = np.array([144e6, 1.4e9, 3e9, 5e9])
    s = np.array([10e-3, 1.8e-3, 1e-4, 1e-4])  # the last two are 3 sigma limits far below the extrapolation
    e = np.array([5e-4, 1e-4, 3.3e-5, 3.3e-5])



    pl = sed.fit("power_law", nu, s, e, limit=[False, False, True, True])
    det = sed.fit("power_law", nu[:2], s[:2], e[:2])
    assert pl.params[1] < det.params[1] and pl.minus2lnl > det.minus2lnl + 9  # the limits pull the slope down and show the model is wrong
    with pytest.raises(InvalidDataError, match="cannot constrain"):
        sed.fit("power_law", nu, s, e, limit=[False, True, True, True])


def test_luminosities():
    cos = FlatLambdaCDM(70, 0.3)
    d = cos.luminosity_distance(0.1).value * sed.MPC
    lum = sed.radio_luminosity(1e-3, 144e6, 144e6, -0.7, 0.1, cos)
    assert lum == pytest.approx(4 * np.pi * d**2 * 1e-29 * 1.1**-0.3)
    # a power law must give the same rest-frame luminosity whatever the frequency it was observed at
    a = sed.radio_luminosity(1e-3, 144e6, 1.4e9, -0.7, 0.5)
    b = sed.radio_luminosity(1e-3 * (1.4 / 0.144) ** -0.7, 1.4e9, 1.4e9, -0.7, 0.5)
    assert a == pytest.approx(b)
    nu = np.array([600, 857, 1200, 1874, 2998]) * 1e9
    f = sed.fit("modified_blackbody", nu, sed.modified_blackbody(nu, -3.0, 30.0, 1.8, z=0.1), 0.05 * sed.modified_blackbody(nu, -3.0, 30.0, 1.8, z=0.1), z=0.1)
    assert f.params[1] == pytest.approx(30, abs=0.5)
    # Kennicutt & Evans-like galaxy: 1e10 Lsun and 1e22/2.6 dex
    assert sed.q_ir(1e10, 1e10 * sed.L_SUN / 3.75e12 / 10**2.6) == pytest.approx(2.6)
