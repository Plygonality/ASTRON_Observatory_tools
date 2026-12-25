from __future__ import annotations

import numpy as np
import pytest
from astropy.io import fits

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import Beam, RadioImage, make_wcs, read_image
from achird_radio.core.units import lambda_squared
from achird_radio.polarimetry import leakage, qufit
from achird_radio.polarimetry import rmsynth as R

HBA = np.linspace(120.1e6, 167.9e6, 480)
LBAND = np.linspace(1.30e9, 1.43e9, 64)


def pol(freq, p, rm, chi0_deg):
    return p * np.exp(2j * (np.radians(chi0_deg) + rm * lambda_squared(freq)))


def test_setup_matches_theory():
    s = R.setup(HBA)
    span = np.ptp(lambda_squared(HBA))
    assert s.fwhm == pytest.approx(3.79 / span, rel=0.03)  # Schnitzeler et al. 2009: 3.79/Δλ² for uniform λ² coverage
    assert s.fwhm == pytest.approx(1.2, abs=0.1) and s.max_scale < s.fwhm and "not resolved" in s.describe
    assert R.setup(LBAND).max_scale == pytest.approx(np.pi / lambda_squared(1.43e9))
    r = R.rmsf(s, R.phi_axis(s, 50))
    assert abs(r[len(r) // 2] - 1) < 1e-12


@pytest.mark.parametrize("freq", [HBA, LBAND])
def test_noise_free_recovery(freq):
    s = R.setup(freq)
    phi = R.phi_axis(s, 60 * s.fwhm, 10)
    rm, chi = 17.3 * s.fwhm, 35.0
    p = pol(freq, 2.0, rm, chi)
    f = R.synthesize(p.real, p.imag, s, phi)
    k = R.peaks(f, s, phi, 1e-3)
    assert k.rm == pytest.approx(rm, abs=2e-3 * s.fwhm) and k.p == pytest.approx(2.0, rel=5e-3)
    assert k.angle0 == pytest.approx(chi, abs=np.degrees(5e-3 * s.fwhm * s.lam2_0) + 0.1)


def test_errors_describe_the_scatter():
    r = np.random.default_rng(0)
    s = R.setup(HBA)
    phi = R.phi_axis(s, 60, 8)
    n = 3000
    p = pol(HBA, 1.0, 23.456, 10.0)[:, None] + 1.3 * (r.normal(size=(480, n)) + 1j * r.normal(size=(480, n)))
    noise = R.fdf_noise(np.full(480, 1.3), s.weights)
    assert noise == pytest.approx(1.3 / np.sqrt(480))
    k = R.peaks(R.synthesize(p.real, p.imag, s, phi), s, phi, noise)
    assert np.mean(k.rm) == pytest.approx(23.456, abs=5 * np.std(k.rm) / np.sqrt(n))
    ratio = np.std(k.rm) / np.mean(k.e_rm)
    d = (k.angle0 - 10 + 90) % 180 - 90
    print("rm error ratio", ratio, "angle ratio", np.std(d) / np.mean(k.e_angle0))
    assert ratio == pytest.approx(1, abs=0.15) and np.std(d) / np.mean(k.e_angle0) == pytest.approx(1, abs=0.15)
    assert np.mean(k.p) == pytest.approx(1.0, abs=0.01) and np.mean(k.p_raw) > np.mean(k.p)


def test_false_detections_are_rare_at_8_sigma():
    r = np.random.default_rng(1)
    s = R.setup(HBA)
    phi = R.phi_axis(s, 100, 5)
    f = R.synthesize(r.normal(size=(480, 5000)), r.normal(size=(480, 5000)), s, phi)
    k = R.peaks(f, s, phi, 1 / np.sqrt(480))
    assert np.isnan(k.rm).all()
    assert np.mean(k.snr > 5) > 1e-4  # 5 sigma is not enough with this many independent Faraday depths


def test_clean_separates_two_components():
    s = R.setup(HBA)
    phi = R.phi_axis(s, 40, 8)
    p = pol(HBA, 1.0, 5.0, 0) + pol(HBA, 0.4, 5.0 + 3 * s.fwhm, 60)
    f = R.synthesize(p.real, p.imag, s, phi)
    c = R.clean(f, s, phi, 0.005)
    a = np.abs(c.fdf)
    for rm, amp in ((5.0, 1.0), (5.0 + 3 * s.fwhm, 0.4)):
        assert a[np.abs(phi - rm) < 0.4 * s.fwhm].max() == pytest.approx(amp, rel=0.05)
    far = (np.abs(phi - 5) > 2 * s.fwhm) & (np.abs(phi - 5 - 3 * s.fwhm) > 2 * s.fwhm)
    assert a[far].max() < 0.02 < 0.05 < np.abs(f)[far].max()
    # components and residual together give back the input exactly
    model = sum(x * np.exp(2j * ph * (s.lam2 - s.lam2_0)) for x, ph in zip(c.components, phi) if x != 0)
    assert np.allclose(R.synthesize(model.real, model.imag, s, phi) + c.residual, f, atol=1e-9)


def test_cubes_in_chunks(tmp_path):
    r = np.random.default_rng(0)
    w = make_wcs(150, 60, 40, 5.0)
    h = fits.Header()
    h["SYNTHET"] = True
    rm = np.linspace(-20, 20, 40)[None, :] * np.ones((40, 1))
    p = np.exp(2j * (0.3 + rm * lambda_squared(HBA)[:, None, None])) + 0.5 * (r.normal(size=(480, 40, 40)) + 1j * r.normal(size=(480, 40, 40)))
    p[7] = np.nan
    q, u = (RadioImage(x.astype(np.float32), w, h, Beam(20, 20), HBA, "Jy/beam") for x in (p.real, p.imag))
    a = R.synthesize_cubes(q.write(tmp_path / "q.fits"), u.write(tmp_path / "u.fits"), tmp_path / "a", phi_max=40, max_bytes=3e6, save_fdf=True, weights="uniform")
    b = R.synthesize_cubes(q, u, tmp_path / "b", phi_max=40, weights="uniform")
    m = read_image(a["rm"])
    assert np.abs(m.data - rm).max() < 0.35 and m.synthetic and np.allclose(m.data, read_image(b["rm"]).data, atol=1e-4)
    cube = fits.getdata(a["fdf"])
    fits.open(a["fdf"]).verify("exception")
    assert np.allclose(cube.max(0), read_image(a["p_raw"]).data, rtol=0.05)
    with pytest.raises(InvalidDataError, match="common_beam"):
        R.synthesize_cubes(q.replace(beams=[Beam(20, 20)] * 480), u, tmp_path / "c")


def test_leakage_and_derotation():
    r = np.random.default_rng(0)
    i = r.uniform(5, 50, (40, 480))
    q, u = 0.012 * i + 0.05 * r.normal(size=i.shape), -0.006 * i + 0.05 * r.normal(size=i.shape)
    q[0] += 5  # one polarised source
    k = leakage.measure(i, q, u, 0.05)
    assert np.mean(k.q) == pytest.approx(0.012, abs=3e-4) and np.mean(k.u) == pytest.approx(-0.006, abs=3e-4)
    q2, u2 = leakage.correct(i, q, u, k, axis=1)
    assert abs(np.median(q2[1:] / i[1:])) < 1e-4
    p = pol(HBA, 1, 12.0, 20)
    a, b = leakage.derotate(p.real, p.imag, HBA, 12.0)
    assert np.allclose(np.degrees(0.5 * np.arctan2(b, a)), 20)
    lo, hi = leakage.leakage_window(np.array([0.5, 1.5]), 1.0)
    assert (lo, hi) == (-2.0, 0.5)
    with pytest.raises(InvalidDataError, match="sources"):
        leakage.measure(i[:2], q[:2], u[:2], 0.05)


def test_qu_fit_selects_the_right_model():
    r = np.random.default_rng(3)
    l2 = lambda_squared(LBAND)
    s = np.full(64, 0.02)
    n = 0.02 * (r.normal(size=64) + 1j * r.normal(size=64))
    one = pol(LBAND, 1.0, 40, 10) + n
    best = qufit.fit(one.real, one.imag, s, LBAND)[0]
    assert (best.kind, best.n) == ("screen", 1) and best.rm[0] == pytest.approx(40, abs=4 * best.e_rm[0]) and best.chi2 / best.dof == pytest.approx(1, abs=0.3)
    disp = pol(LBAND, 1.0, 40, 10) * np.exp(-2 * 12.0**2 * l2**2) + n
    best = qufit.fit(disp.real, disp.imag, s, LBAND, max_components=1)[0]
    assert best.kind == "external" and best.params[3] == pytest.approx(12, abs=4 * best.errors[3])


def test_smooth_leakage_does_not_copy_polarisation_to_other_sources():
    """Seven of sixteen bright sources are polarised. With leakage per channel their signal appears in the unpolarised ones."""
    r = np.random.default_rng(0)
    f = 120e6 + 2e5 * np.arange(240)
    lam2 = lambda_squared(f)
    n = 16
    i = np.exp(r.uniform(np.log(0.3), np.log(3), n))[:, None] * np.ones(len(f))
    pol = np.where(np.arange(n) < 7, 0.03, 0.0)[:, None] * i * np.exp(2j * (r.uniform(0, 3, n)[:, None] + r.uniform(-80, 80, n)[:, None] * lam2))
    lq = 0.008 + 0.002 * (f - f.mean()) / np.ptp(f)
    q = pol.real + lq * i + 1e-3 * r.normal(size=i.shape)
    u = pol.imag - 0.005 * i + 1e-3 * r.normal(size=i.shape)
    raw = leakage.measure(i, q, u, np.full(len(f), 1e-3))
    s = raw.smooth(f, 2)
    assert np.abs(s.q - lq).max() < 1.2e-3 and np.abs(s.q - lq).max() < 0.3 * np.abs(raw.q - lq).max()
    setup = R.setup(f)
    phi = R.phi_axis(setup, 100.0)
    noise = R.fdf_noise(np.full(len(f), 1e-3), np.ones(len(f)))
    snr = {}
    for name, lk in (("raw", raw), ("smooth", s)):
        cq, cu = leakage.correct(i.T, q.T, u.T, lk)
        a = np.abs(R.synthesize(cq, cu, setup, phi))[np.abs(phi) > 5][:, 7:]
        snr[name] = a.max() / noise
    assert snr["raw"] > 8 and snr["smooth"] < 6


def test_peak_position_is_exact_at_high_signal_to_noise():
    f = 120e6 + 2e5 * np.arange(240)
    s = R.setup(f)
    phi = R.phi_axis(s, 60.0)
    rm = np.linspace(20, 21, 25)
    p = np.exp(2j * rm * lambda_squared(f)[:, None])
    m = R.peaks(R.synthesize(p.real, p.imag, s, phi), s, phi, 1e-3)
    assert np.abs(m.rm - rm).max() < 1e-3 * s.fwhm and np.abs(m.p_raw - 1).max() < 2e-3
