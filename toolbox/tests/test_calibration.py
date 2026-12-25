"""Calibration: injected gains, delays and RFI must come back out."""

from __future__ import annotations

import numpy as np
import pytest

from achird_radio import _kernels as K
from achird_radio.calibration import averaging, flagging, flux_scale, ionosphere, solve
from achird_radio.calibration.dp3 import Parset, lofar_hba_preprocess
from achird_radio.calibration.h5parm import read_h5parm, write_h5parm
from achird_radio.calibration.skymodel import Component, SkyModel
from achird_radio.core import ms as msio
from achird_radio.core.errors import ConvergenceError, InvalidDataError

CFG = msio.SimConfig(n_ant=12, n_time=8, freq_hz=tuple(140e6 + 1e6 * np.arange(4)), max_radius_m=3000)
SKY = SkyModel([Component(180.2, 52.1, 5.0, 150e6, name="a", patch="p0"), Component(179.4, 51.7, 2.0, 150e6, (-1.0,), name="b", patch="p1")])


def random_gains(shape, seed=0, amp=0.2):
    r = np.random.default_rng(seed)
    return (1 + r.normal(0, amp, shape)) * np.exp(1j * r.uniform(-np.pi, np.pi, shape))


def unref(g):  # remove the free phase, using antenna 0 (axis -1 is antenna)
    return g * np.exp(-1j * np.angle(g[..., :1]))


def test_flux_scale_coefficients_are_the_published_ones():
    """Values typed from the papers, with the precision printed there."""
    sh12 = {"3C48": (64.768, -0.387, -0.420, 0.181), "3C147": (66.738, -0.022, -1.012, 0.549), "3C196": (83.084, -0.699, -0.110), "3C286": (27.477, -0.158, 0.032, -0.180),
            "3C295": (97.763, -0.582, -0.298, 0.583, -0.363), "3C380": (77.352, -0.767)}
    assert flux_scale.SH12 == sh12
    pb17 = {"3C48": ("1.3253", "-0.7553", "-0.1914", "0.0498"), "3C147": ("1.4516", "-0.6961", "-0.201", "0.064", "-0.046", "0.029"), "3C196": ("1.2872", "-0.8530", "-0.153", "-0.0200", "0.0201"),
            "3C286": ("1.2481", "-0.4507", "-0.1798", "0.0357"), "3C295": ("1.4701", "-0.7658", "-0.2780", "-0.0347", "0.0399")}
    assert set(flux_scale.PB17) == set(pb17)
    for k, row in pb17.items():
        assert tuple(f"{x:.{len(p.split('.')[1])}f}" for x, p in zip(flux_scale.PB17[k], row, strict=True)) == row


def test_flux_scales_agree_where_they_overlap():
    for name in flux_scale.PB17:
        a, b = (float(flux_scale.calibrator_flux(name, 150e6, s)) for s in ("SH12", "PB17"))
        assert a == pytest.approx(b, rel=0.10), name
    # Published comparison: PB17 is 98.1 % of SH12 for 3C 196 at 73.8 MHz.
    r = flux_scale.calibrator_flux("3C196", 73.8e6, "PB17") / flux_scale.calibrator_flux("3C196", 73.8e6)
    assert float(r) == pytest.approx(0.981, abs=0.01)
    assert float(flux_scale.calibrator_flux("3C 196", 150e6)) == pytest.approx(83.084)
    with pytest.raises(InvalidDataError, match="valid from"):
        flux_scale.calibrator_flux("3C196", 1.4e9)
    assert flux_scale.nearest_calibrator(123.4, 48.2) == "3C196" and flux_scale.nearest_calibrator(0, 0) is None


def test_predict_matches_direct_sum_for_points_and_gaussians():
    *_, uvw = msio.simulated_layout(CFG)
    f = np.array(CFG.freq_hz)
    c = Component(180.3, 52.2, 2.0, 150e6, (-0.8, 0.1), maj=60, min=30, pa=35)
    v = SkyModel([c]).predict(uvw, f, CFG.ra, CFG.dec)
    # Independent: represent the Gaussian by a fine grid of point sources in the tangent plane.
    lmn = msio.radec_to_lmn(c.ra, c.dec, CFG.ra, CFG.dec)
    p, s = np.radians(c.pa), msio.U.ARCSEC * msio.U.FWHM_TO_SIGMA
    a, b = np.meshgrid(np.linspace(-6, 6, 61), np.linspace(-6, 6, 61))
    w = np.exp(-0.5 * (a**2 + b**2)).ravel()
    w /= w.sum()
    l = lmn[0] + (a * c.maj * np.sin(p) + b * c.min * np.cos(p)).ravel() * s
    m = lmn[1] + (a * c.maj * np.cos(p) - b * c.min * np.sin(p)).ravel() * s
    i = np.arange(0, len(uvw), 37)
    ph = 2 * np.pi * (uvw[i, 0:1] * l + uvw[i, 1:2] * m + uvw[i, 2:3] * lmn[2]) / msio.U.C
    want = np.stack([(w * np.exp(1j * ph * nu)).sum(1) * c.flux_at(nu) for nu in f], -1)
    assert np.abs(v[i] - want).max() < 2e-6


def test_skymodel_round_trip_and_wsclean_component_list(tmp_path):
    sky = SkyModel([Component(359.99, -5.5, 1.25, 144e6, (-0.7, 0.02), maj=12, min=8, pa=33, name="g", patch="x"), *SKY.components])
    r = SkyModel.read(sky.write(tmp_path / "m.txt"))
    for a, b in zip(sky.components, r.components):
        assert (b.ra, b.dec) == pytest.approx((a.ra, a.dec), abs=1e-7)
        assert (b.flux, b.maj, b.min, b.pa, b.patch, b.name) == pytest.approx((a.flux, a.maj, a.min, a.pa, a.patch, a.name))
        assert b.spectrum == pytest.approx(a.spectrum)
    (tmp_path / "w.txt").write_text(
        "Format = Name, Type, Ra, Dec, I, SpectralIndex, LogarithmicSI, ReferenceFrequency='147000000', MajorAxis, MinorAxis, Orientation\n"
        "s0c0,POINT,-12:00:00.0,-00.30.00.0,1.5,[-0.1,0.2],false,147000000.0,,,\n", encoding="utf-8")
    c = SkyModel.read(tmp_path / "w.txt").components[0]
    assert c.ra == pytest.approx(180) and c.dec == pytest.approx(-0.5) and not c.log_si
    assert float(c.flux_at(147e6 * 1.1)) == pytest.approx(1.5 - 0.01 + 0.002)
    assert len(SkyModel([Component(180 + i, 50, 1 + i, 1e8) for i in range(5)]).group(3).patches) == 3


@pytest.fixture(scope="module")
def corrupted(tmp_path_factory):
    d = tmp_path_factory.mktemp("cal")
    _, _, a1, a2, ti, uvw = msio.simulated_layout(CFG)
    m = SKY.predict(uvw, np.array(CFG.freq_hz), CFG.ra, CFG.dec)
    g = np.repeat(random_gains((CFG.n_time // 2, CFG.n_ant, 1, 2)), 2, axis=0) * np.ones((1, 1, 4, 1))
    msio.simulate_ms(d / "c.ms", msio.SimConfig(**{**CFG.__dict__, "sefd_noise_jy": 0.05}), m, g)
    return d / "c.ms", g, m


def test_direction_independent_gains_and_chi2(corrupted):
    path, truth, model = corrupted
    s = solve.calibrate_ms(path, SKY, solint_time=2)
    assert s.converged_fraction == 1 and s.gains.shape == (4, 1, 12, 1, 2)
    got = unref(np.moveaxis(s.gains[:, 0, :, 0], 1, -1))
    want = unref(np.moveaxis(truth[::2, :, 0], 1, -1))
    pull = (got - want)[..., 1:] / np.moveaxis(s.error[:, 0, :, 0], 1, -1)[..., 1:]
    # Errors hold the other antennas fixed, so they are slightly optimistic for a 12-station array.
    assert 0.8 < np.std(np.concatenate([pull.real.ravel(), pull.imag.ravel()])) < 1.6
    assert np.nanmedian(s.chi2_red) == pytest.approx(1.0, abs=0.05)
    r = solve.apply_solutions(path, s)
    assert r["without_solution"] == 0
    for b in msio.iter_blocks(path, "CORRECTED_DATA"):
        assert np.sqrt(np.mean(np.abs(b.vis[..., 0] - model[b.rows]) ** 2)) < 0.12
        assert np.abs(b.vis[..., 1]).mean() < 0.15, "cross-hands stay at the noise level"


def test_small_memory_blocks_give_the_same_solutions(corrupted):
    path, *_ = corrupted
    a = solve.calibrate_ms(path, SKY, solint_time=2)
    b = solve.calibrate_ms(path, SKY, solint_time=2, max_bytes=2e4)
    assert np.allclose(a.gains, b.gains, atol=1e-12) and np.allclose(a.time, b.time)


def test_direction_dependent_gains():
    _, _, a1, a2, ti, uvw = msio.simulated_layout(CFG)
    f = np.array(CFG.freq_hz)
    m = np.stack([SKY.patch(p).predict(uvw, f, CFG.ra, CFG.dec) for p in SKY.patches])
    g = random_gains((2, CFG.n_ant), 3, 0.1)
    v = sum(g[d][a1][:, None] * m[d] * g[d][a2][:, None].conj() for d in range(2))
    got, _, x2, it = solve.solve_arrays(v[..., None], m[..., None], np.ones((*v.shape, 1)), a1, a2, CFG.n_ant,
                                        cfg=solve.SolveConfig(max_iter=2000, tol=1e-10))
    assert (it > 0).all()
    assert np.allclose(unref(got[0, 0, :, :, 0].T), unref(g), atol=1e-4)
    # A direction-independent solve cannot describe these data.
    _, _, x1, _ = solve.solve_arrays(v[..., None], m.sum(0)[..., None], np.ones((*v.shape, 1)), a1, a2, CFG.n_ant)
    assert x1[0, 0, 0] > 1e3 * x2[0, 0, 0]


def test_phase_only_dead_antenna_and_failure_modes():
    _, _, a1, a2, _, uvw = msio.simulated_layout(CFG)
    m = SKY.predict(uvw, np.array(CFG.freq_hz), CFG.ra, CFG.dec)[..., None]
    g = np.exp(1j * np.random.default_rng(5).uniform(-3, 3, CFG.n_ant))
    v = g[a1][:, None, None] * m * g[a2][:, None, None].conj()
    v[(a1 == 3) | (a2 == 3)] = np.nan
    w = np.ones(v.shape)
    got, *_ = solve.solve_arrays(v, m, w, a1, a2, CFG.n_ant, cfg=solve.SolveConfig("phase"))
    got = got[0, 0, :, 0, 0]
    live = np.arange(CFG.n_ant) != 3
    assert np.isnan(got[3]) and np.allclose(np.abs(got[live]), 1)
    assert np.allclose(unref(got[live]), unref(g[live]), atol=1e-5)
    with pytest.raises(ValueError, match="out of range"):
        solve.solve_arrays(v, m, w, a1, a2 + 5, CFG.n_ant)
    _, _, _, it = solve.solve_arrays(np.where(np.isnan(v), 0, v), m, w, a1, a2, CFG.n_ant, cfg=solve.SolveConfig(max_iter=2))
    assert (it < 0).all(), "a solve that stops early must be reported as not converged"


def test_unconverged_solve_raises_on_request(corrupted):
    with pytest.raises(ConvergenceError):
        solve.calibrate_ms(corrupted[0], SKY, cfg=solve.SolveConfig(max_iter=2), require_converged=0.9)


def test_results_do_not_depend_on_threads(corrupted):
    n = K.max_threads()
    try:
        K.set_threads(1)
        a = solve.calibrate_ms(corrupted[0], SKY, solint_time=2).gains
        K.set_threads(max(4, n))
        b = solve.calibrate_ms(corrupted[0], SKY, solint_time=2).gains
    finally:
        K.set_threads(n)
    assert np.array_equal(a, b)


def test_h5parm_round_trip(corrupted, tmp_path):
    s = solve.calibrate_ms(corrupted[0], SKY, solint_time=2)
    s.gains[0, 0, 2] = np.nan
    r = read_h5parm(write_h5parm(tmp_path / "s.h5", s))
    assert np.allclose(r.gains, s.gains, equal_nan=True) and r.antennas == s.antennas and r.pols == ["XX", "YY"]


def test_clock_and_tec_are_separated_and_ambiguity_is_reported():
    f = np.linspace(120e6, 168e6, 60)
    r = np.random.default_rng(2)
    tec, clk = r.uniform(-0.4, 0.4, 60), r.uniform(-80e-9, 80e-9, 60)
    ph = ionosphere.tec_phase(tec[:, None], f) + ionosphere.clock_phase(clk[:, None], f)
    fit = ionosphere.fit_clock_tec(np.angle(np.exp(1j * (ph + r.normal(0, 0.02, ph.shape)))), f, weight=np.full(60, 0.02**-2))
    for got, err, want in ((fit.dtec, fit.e_dtec, tec), (fit.clock_s, fit.e_clock_s, clk)):
        pull = (got - want) / err
        assert np.abs(pull).max() < 5 and 0.7 < pull.std() < 1.3
    assert fit.ambiguity_sigma.min() > 5
    # With 30 times the noise some solutions land on the wrong 2 pi branch. None of those may claim to be certain.
    noisy = ionosphere.fit_clock_tec(np.angle(np.exp(1j * (ph + r.normal(0, 0.6, ph.shape)))), f, weight=np.full(60, 0.6**-2))
    wrong = np.abs(noisy.dtec - tec) > 6 * noisy.e_dtec
    assert wrong.any() and noisy.ambiguity_sigma[wrong].max() < 5
    only = ionosphere.fit_clock_tec(ionosphere.tec_phase(tec[:, None], f), f, fit_clock=False)
    assert np.allclose(only.dtec, tec, atol=1e-9) and (only.clock_s == 0).all()


def test_tec_screen_interpolates_and_knows_its_uncertainty():
    r = np.random.default_rng(1)
    x = r.uniform(-50, 50, (40, 2))
    plane = lambda p: 0.02 + 2e-4 * p[:, 0] - 1e-4 * p[:, 1]  # noqa: E731
    q = np.array([[0.0, 0.0], [10, -20], [400, 0]])
    y, e = ionosphere.fit_tec_screen(x, plane(x), q, noise_tecu=1e-4)
    assert np.allclose(y[:2], plane(q[:2]), atol=2e-3) and e[2] > 5 * e[0]


def test_flagger_finds_rfi_and_leaves_clean_data_alone():
    r = np.random.default_rng(0)
    nt, nc = 200, 128
    bg = 1 + 0.5 * np.sin(np.linspace(0, 3, nc)) + 0.3 * np.cos(np.linspace(0, 6, nt))[:, None]
    clean = np.stack([bg + r.normal(0, 0.1, (nt, nc)) for _ in range(4)])
    assert flagging.flag_dynamic_spectra(clean).mean() < 0.005
    bad, truth = clean.copy(), np.zeros(clean.shape, bool)
    truth[0, :, 40] = truth[1, 60:64, :] = truth[2, 20:90, 77:79] = True
    truth[3, 100, 100] = True
    bad[0, :, 40] += 0.4  # persistent carrier at 4 sigma per sample
    bad[1, 60:64] += 1.0
    bad[2, 20:90, 77:79] += 0.5
    bad[3, 100, 100] += 5
    f = flagging.flag_dynamic_spectra(bad)
    assert f[truth].mean() > 0.97 and f[~truth].mean() < 0.02
    bad[0, 5, 5] = np.nan
    assert flagging.flag_dynamic_spectra(bad)[0, 5, 5]


def test_sir_operator_matches_its_definition():
    r = np.random.default_rng(3)
    for eta in (0.1, 0.3, 0.5):
        f = (r.random(60) < 0.4).astype(np.uint8)
        want = np.zeros(60, bool)
        for a in range(60):
            for b in range(a + 1, 61):
                if f[a:b].sum() >= (1 - eta) * (b - a) - 1e-9:
                    want[a:b] = True
        assert np.array_equal(K.sir_operator(f, eta).astype(bool), want)


def test_flag_ms_only_adds_flags(tmp_path):
    cfg = msio.SimConfig(n_ant=6, n_time=60, freq_hz=tuple(140e6 + 1e5 * np.arange(32)), sefd_noise_jy=0.1)
    *_, a1, a2, ti, uvw = msio.simulated_layout(cfg)
    m = np.ones((len(a1), 32), complex)
    m[:, 12] += 3
    msio.simulate_ms(tmp_path / "f.ms", cfg, m)
    dry = flagging.flag_ms(tmp_path / "f.ms", dry_run=True)
    assert dry["flagged_before"] == 0 and not dry["written"]
    rep = flagging.flag_ms(tmp_path / "f.ms", edge_channels=1)
    fl = np.concatenate([b.flag for b in msio.iter_blocks(tmp_path / "f.ms")])
    assert fl[:, 12].mean() > 0.98 and fl[:, 0].all() and fl.mean() == pytest.approx(rep["flagged_after"])
    assert flagging.bad_antennas(rep) == []


def test_averaging_is_weighted_and_smearing_limits_hold(corrupted):
    b = next(msio.iter_blocks(corrupted[0]))
    b.weight = np.random.default_rng(0).uniform(0.5, 2, b.vis.shape).astype(np.float32)
    b.flag = np.random.default_rng(1).random(b.vis.shape) < 0.2
    av = averaging.average_block(b, 2, 3)
    sel = (b.ant1 == 1) & (b.ant2 == 4) & (b.time <= np.unique(b.time)[1])
    w = np.where(b.flag, 0, b.weight)[sel][:, :3, 0]
    k = np.flatnonzero((av.ant1 == 1) & (av.ant2 == 4))[0]
    assert av.vis[k, 0, 0] == pytest.approx((w * b.vis[sel][:, :3, 0]).sum() / w.sum(), rel=1e-5)
    assert av.weight.sum() == pytest.approx(np.where(b.flag, 0, b.weight).sum(), rel=1e-5) and av.vis.shape[1] == 2
    dnu, dt = averaging.max_averaging(2.0, 6.0, 144e6, 0.02)
    assert 1 - averaging.bandwidth_smearing(2.0, 6.0, dnu, 144e6) == pytest.approx(0.02, abs=1e-6)
    assert 1 - averaging.time_smearing(2.0, 6.0, dt) == pytest.approx(0.02, abs=1e-6)


def test_dp3_parset_text():
    t = lofar_hba_preprocess("in.ms", "out.ms").applycal("sol.h5", "phase000").text()
    assert "steps = [flagbl,aoflag,average,applycal]" in t and "aoflag.type = aoflagger" in t and "msout.storagemanager = dysco" in t
    with pytest.raises(InvalidDataError, match="twice"):
        Parset("a").average().average()


def test_average_ms_matches_the_block_average(tmp_path):
    from achird_radio.calibration.averaging import average_block, average_ms

    c = msio.SimConfig(n_ant=6, n_time=10, sefd_noise_jy=0.5, freq_hz=tuple(144e6 + 1e5 * np.arange(7)))
    src = msio.simulate_ms(tmp_path / "a.ms", c)
    b = next(msio.iter_blocks(src.path))
    f = b.flag.copy()
    f[::7, 2] = True
    msio.write_column(src.path, "FLAG", iter([(b.rows, f)]))
    ref = average_block(next(msio.iter_blocks(src.path)), 4, 3)
    for limit in (None, 1.0):  # all at once, and one averaging interval at a time
        out = average_ms(src.path, tmp_path / f"b{limit}.ms", 4, 3, max_bytes=limit)
        assert out.n_row == 15 * 3 and out.synthetic and np.allclose(out.freq[0], ref.freq) and out.antennas == src.antennas and out.interval == 4 * src.interval
        a = next(msio.iter_blocks(out.path))
        assert np.array_equal(a.vis, ref.vis) and np.array_equal(a.flag, ref.flag) and np.allclose(a.weight, ref.weight) and np.allclose(a.uvw, ref.uvw) and np.allclose(a.time, ref.time)
        with msio._tables().table(f"{out.path}::SPECTRAL_WINDOW", ack=False) as t:
            assert t.getcell("CHAN_WIDTH", 0) == pytest.approx([3e5, 3e5, 1e5])


def test_flagger_accepts_a_gap_in_frequency(tmp_path):
    f = np.r_[139e6 + 2e5 * np.arange(16), 146e6 + 2e5 * np.arange(16)]
    c = msio.SimConfig(n_ant=6, n_time=20, sefd_noise_jy=0.5, freq_hz=tuple(f))
    n = 15 * 20
    model = np.broadcast_to(np.where(f < 145e6, 80.0, 72.0), (n, 32)).astype(complex)  # a step at the gap, far above the noise
    msio.simulate_ms(tmp_path / "a.ms", c, model)
    assert flagging.flag_ms(tmp_path / "a.ms", dry_run=True)["flagged_after"] < 0.02
    assert flagging._bands(f) == [slice(0, 16), slice(16, 32)] and flagging._bands(f[:16]) == [slice(0, 16)] and flagging._bands(f[14:30]) == [slice(0, 16)]
