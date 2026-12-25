"""Imaging without external programs: orientation, flux scale, adjointness, primary beams, mosaics and configurations."""

from __future__ import annotations

import numpy as np
import pytest
from astropy.io import fits

from achird_radio.calibration.skymodel import Component, SkyModel
from achird_radio.core import ms as msio
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import Beam, RadioImage, gaussian_kernel, make_wcs
from achird_radio.imaging import casa, mosaic, primary_beam, quicklook, wsclean

CFG = msio.SimConfig(n_ant=20, n_time=30, interval_s=400, max_radius_m=3000, freq_hz=(144e6, 148e6), sefd_noise_jy=0.05)
SKY = SkyModel([Component(180.35, 52.25, 3.0, 146e6, (0.0,)), Component(179.8, 51.8, 1.0, 146e6, (0.0,))])


@pytest.fixture(scope="module")
def ms(tmp_path_factory):
    p = tmp_path_factory.mktemp("im") / "s.ms"
    *_, uvw = msio.simulated_layout(CFG)
    msio.simulate_ms(p, CFG, SKY.predict(uvw, np.array(CFG.freq_hz), CFG.ra, CFG.dec))
    return p


def test_quicklook_puts_sources_at_the_right_place_and_flux(ms):
    r = quicklook.image_ms(ms, 512, 10.0, niter=2000, robust=0.0)
    im = r.restored
    assert im.synthetic
    for c in SKY.components:
        x, y = im.wcs.world_to_pixel_values(c.ra, c.dec)
        x, y = int(round(float(x))), int(round(float(y)))
        cut = im.data[y - 3:y + 4, x - 3:x + 4]
        assert cut.max() == pytest.approx(c.flux, rel=0.05)
        iy, ix = np.unravel_index(cut.argmax(), cut.shape)
        assert abs(iy - 3) <= 1 and abs(ix - 3) <= 1
    assert r.model.sum() == pytest.approx(4.0, rel=0.05)
    assert mosaic.robust_rms(r.residual) < 0.2 * mosaic.robust_rms(r.dirty.data)


def test_natural_weighting_reaches_the_expected_noise(tmp_path):
    cfg = msio.SimConfig(**{**CFG.__dict__, "sefd_noise_jy": 1.0})
    msio.simulate_ms(tmp_path / "n.ms", cfg)
    r = quicklook.image_ms(tmp_path / "n.ms", 256, 10.0, weighting="natural")
    n = r.sum_weight  # Stokes I = (XX + YY) / 2 halves the variance, so its weight is 2 / σ²
    assert n == pytest.approx(2 * 190 * 30 * 2)
    assert r.dirty.data.std() == pytest.approx(n**-0.5, rel=0.05)


def test_small_blocks_do_not_change_the_image(ms):
    a, b = (quicklook.image_ms(ms, 128, 20.0, max_bytes=m).dirty.data for m in (None, 1e5))
    assert np.allclose(a, b, atol=1e-5)


def test_degrid_is_the_adjoint_of_gridding():
    *_, uvw = msio.simulated_layout(CFG)
    f = np.array(CFG.freq_hz)
    r = np.random.default_rng(0)
    img = r.normal(size=(64, 64))
    v = r.normal(size=(len(uvw), 2)) + 1j * r.normal(size=(len(uvw), 2))
    a = np.vdot(quicklook.degrid(img, uvw, f, 30.0, 1e-9), v).real
    b = np.sum(img * quicklook.grid_image(uvw, f, v, np.ones(v.shape), 64, 30.0, 1e-9))
    assert a == pytest.approx(b, rel=1e-7)


def test_degrid_matches_the_direct_transform_far_off_axis():
    cfg = msio.SimConfig(max_radius_m=20000.0, n_ant=10, n_time=5)
    *_, uvw = msio.simulated_layout(cfg)
    f = np.array(cfg.freq_hz)
    w = make_wcs(cfg.ra, cfg.dec, 1024, 12.0)
    img = np.zeros((1024, 1024))
    img[900, 60] = 1.5
    ra, dec = (float(v) for v in w.pixel_to_world_values(60, 900))
    want = SkyModel([Component(ra, dec, 1.5, 146e6, (0.0,))]).predict(uvw, f, cfg.ra, cfg.dec)
    assert np.abs(quicklook.degrid(img, uvw, f, 12.0, 1e-9) - want).max() < 1e-7


def test_beam_fit_recovers_a_known_beam():
    b = Beam(40, 25, 65)
    k = gaussian_kernel(b.covariance(), make_wcs(0, 0, 128, 5.0))
    p = np.zeros((128, 128))
    h = k.shape[0] // 2
    p[64 - h:65 + h, 64 - h:65 + h] = k
    got = quicklook.fit_beam(p, 5.0)
    assert (got.maj, got.min, got.pa) == pytest.approx((40, 25, 65), rel=1e-4)


def test_wsclean_configuration_checks():
    a = wsclean.preset("lofar-hba-6arcsec").arguments("x")
    assert a[a.index("-scale") + 1] == "1.5asec" and "-join-channels" in a and a[a.index("-weight") + 1:a.index("-weight") + 3] == ["briggs", "-0.5"]
    for bad in ({"size": 101}, {"weight": "briggs"}, {"join_channels": True}, {"auto_mask": 1.0, "auto_threshold": 3.0}, {"squared_channel_joining": True}):
        with pytest.raises(InvalidDataError):
            wsclean.WSCleanConfig(**bad).check()
    for name in wsclean.PRESETS:
        wsclean.preset(name).check()
    with pytest.raises(InvalidDataError, match="Unknown preset"):
        wsclean.preset("nope")


def test_geometry_and_tclean_mapping(ms):
    g = wsclean.suggest_geometry(ms, 1.0)
    assert g["size"] % 2 == 0 and g["size"] * g["scale_arcsec"] >= 3600
    kw = casa.tclean_arguments(ms, "x", wsclean.preset("vla-l-band", min_uv_l=100.0))
    assert kw["deconvolver"] == "mtmfs" and kw["nterms"] == 3 and kw["robust"] == 0 and kw["uvrange"] == ">100lambda"


def test_primary_beam_correction_is_applied_once():
    w = make_wcs(150, 40, 128, 60.0)
    r = primary_beam.radius_map(RadioImage(np.zeros((128, 128)), w, fits.Header()))
    assert r[64, 64] == pytest.approx(0, abs=1e-9) and r[64, 94] == pytest.approx(0.5, rel=1e-3)
    pb = primary_beam.gaussian(r, 1.0)
    img = RadioImage(2.0 * pb, w, fits.Header(), Beam(60, 60), np.array([1.4e9]))
    out, scale = primary_beam.correct(img, pb, 0.3)
    assert np.allclose(out.data[pb >= 0.3], 2.0) and np.isnan(out.data[pb < 0.3]).all()
    with pytest.raises(InvalidDataError, match="already corrected"):
        primary_beam.correct(out, pb)
    # FWHM of an unblocked aperture is 1.029 λ/D
    hp = np.degrees(1.029 * 0.2141 / 25)
    assert primary_beam.airy(hp / 2, 1.4e9, 25.0) == pytest.approx(0.5, abs=0.01)
    assert primary_beam.wsrt_cos6(0.0, 1.4e9) == 1


def test_mosaic_weights_give_unbiased_flux_and_lower_noise():
    r = np.random.default_rng(0)
    b = Beam(30, 30)
    ims, pbs = [], []
    k = gaussian_kernel(b.covariance(), make_wcs(0, 0, 64, 10.0))
    for dra in (-0.1, 0.1):
        w = make_wcs(150 + dra, 40, 200, 10.0)
        im = RadioImage(np.zeros((200, 200)), w, fits.Header(), b, np.array([1.4e9]))
        pb = primary_beam.gaussian(primary_beam.radius_map(im), 0.6)
        from scipy.signal import fftconvolve

        d = fftconvolve(r.normal(size=(200, 200)), k, "same")
        d *= 0.01 / d.std()
        x, y = (int(round(float(v))) for v in w.world_to_pixel_values(150, 40))
        h = k.shape[0] // 2
        d[y - h:y + h + 1, x - h:x + h + 1] += k * pb[y, x]
        c, _ = primary_beam.correct(im.replace(data=d), pb, 0.1)
        ims.append(c)
        pbs.append(pb)
    m, n = mosaic.mosaic(ims, pbs)
    x, y = (int(round(float(v))) for v in m.wcs.world_to_pixel_values(150, 40))
    assert np.nansum(m.data[y - 5:y + 6, x - 5:x + 6]) / m.pixels_per_beam == pytest.approx(1.0, abs=0.07)
    one = 0.01 / primary_beam.gaussian(0.1 * np.cos(np.radians(40)), 0.6)
    assert n.data[y, x] == pytest.approx(one / np.sqrt(2), rel=0.1)


def test_robust_rms_ignores_sources():
    d = np.random.default_rng(0).normal(0, 1, (300, 300))
    d[100:120, 100:120] += 500
    assert mosaic.robust_rms(d) == pytest.approx(1, rel=0.02)
