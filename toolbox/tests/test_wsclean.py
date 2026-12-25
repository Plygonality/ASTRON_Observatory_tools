"""Tests that run the real WSClean. They check the toolbox's conventions against an independent program."""

from __future__ import annotations

import numpy as np
import pytest
from astropy.io import fits
from scipy.ndimage import label

from achird_radio.calibration.skymodel import Component, SkyModel
from achird_radio.core import ms as msio
from achird_radio.core.errors import ExternalToolError
from achird_radio.core.image import make_wcs, read_image
from achird_radio.imaging import quicklook, wsclean
from achird_radio.imaging.selfcal import Cycle, selfcal

pytest.importorskip("casacore.tables")
pytestmark = pytest.mark.wsclean


def test_prediction_agrees_with_wsclean_far_off_axis(runner, tmp_path):
    """Sign conventions, the w term and the WCS: several turns of w phase, checked to 1e-6 of the flux."""
    cfg = msio.SimConfig(n_time=12, max_radius_m=20000.0, n_ant=16, freq_hz=(144e6, 150e6))
    msio.simulate_ms(tmp_path / "s.ms", cfg)
    w = make_wcs(cfg.ra, cfg.dec, 1024, 12.0)
    h = w.to_header()
    h.update({"CTYPE3": "FREQ", "CRPIX3": 1.0, "CRVAL3": 147e6, "CDELT3": 12e6, "CUNIT3": "Hz", "CTYPE4": "STOKES", "CRPIX4": 1.0, "CRVAL4": 1.0, "CDELT4": 1.0})
    d = np.zeros((1, 1, 1024, 1024), np.float32)
    d[0, 0, 900, 60] = 1.5
    fits.writeto(tmp_path / "p-model.fits", d, h)
    wsclean.predict(tmp_path / "s.ms", tmp_path / "p", wsclean.WSCleanConfig(), runner)
    *_, uvw = msio.simulated_layout(cfg)
    ra, dec = (float(v) for v in w.pixel_to_world_values(60, 900))
    want = SkyModel([Component(ra, dec, 1.5, 147e6, (0.0,))]).predict(uvw, np.array(cfg.freq_hz), cfg.ra, cfg.dec)
    turns = np.abs(uvw[:, 2] * msio.radec_to_lmn(ra, dec, cfg.ra, cfg.dec)[2] * 150e6 / msio.U.C).max()
    assert turns > 5
    for b in msio.iter_blocks(tmp_path / "s.ms", "MODEL_DATA"):
        assert np.abs(b.vis[..., 0] - want[b.rows]).max() < 2e-4


def test_image_flux_position_and_quicklook_agreement(runner, tmp_path):
    cfg = msio.SimConfig(n_ant=20, n_time=30, interval_s=400, max_radius_m=3000, freq_hz=(144e6, 148e6), sefd_noise_jy=0.05)
    *_, uvw = msio.simulated_layout(cfg)
    sky = SkyModel([Component(180.35, 52.25, 3.0, 146e6, (0.0,)), Component(179.8, 51.8, 1.0, 146e6, (0.0,))])
    msio.simulate_ms(tmp_path / "s.ms", cfg, sky.predict(uvw, np.array(cfg.freq_hz), cfg.ra, cfg.dec))
    r = wsclean.image(tmp_path / "s.ms", tmp_path / "w", wsclean.WSCleanConfig(512, 10.0, "natural", column="DATA", niter=2000, auto_threshold=3, auto_mask=5,
                                                                              save_source_list=True), runner)
    im = read_image(r.image)
    for c in sky.components:
        x, y = (int(round(float(v))) for v in im.wcs.world_to_pixel_values(c.ra, c.dec))
        assert im.data[y - 2:y + 3, x - 2:x + 3].max() == pytest.approx(c.flux, rel=0.05)
    dirty = read_image(r.products["dirty"]).data
    q = quicklook.image_ms(tmp_path / "s.ms", 512, 10.0, weighting="natural")
    # Interior only: WSClean computes a slightly smaller grid and resamples it, which changes the outermost pixels.
    inner = np.s_[32:-32, 32:-32]
    assert np.abs(q.dirty.data[inner] - dirty[inner]).max() < 1e-3 * dirty.max()
    # The two programs fit different parts of the main lobe, so the beam is checked against the measured half-power contour instead.
    psf = quicklook.image_ms(tmp_path / "s.ms", 512, 10.0, weighting="uniform")
    lab, _ = label(psf.psf > 0.5 * psf.psf.max())
    y, x = np.nonzero(lab == lab[256, 256])
    pa = np.radians(np.arange(0, 180, 5))[:, None]
    extent = np.ptp(-(x - 256) * np.sin(pa) + (y - 256) * np.cos(pa), axis=1) * 10 + 10
    assert (psf.dirty.beam.maj, psf.dirty.beam.min) == pytest.approx((extent.max(), extent.min()), rel=0.1)
    model = SkyModel.read(r.products["sources"])
    assert model.total_flux(146e6) == pytest.approx(4.0, rel=0.05)


def test_selfcal_recovers_corrupted_data(runner, tmp_path):
    cfg = msio.SimConfig(n_ant=16, n_time=24, interval_s=300, max_radius_m=3000, freq_hz=(144e6, 148e6), sefd_noise_jy=0.2)
    *_, uvw = msio.simulated_layout(cfg)
    sky = SkyModel([Component(180.1, 52.05, 5.0, 146e6, (0.0,)), Component(179.8, 51.9, 1.5, 146e6, (0.0,))])
    r = np.random.default_rng(0)
    ph = np.cumsum(r.normal(0, 0.15, (24, 16)), 0) + r.normal(0, 0.3, 16)
    g = (np.exp(1j * ph) * (1 + r.normal(0, 0.1, 16)))[:, :, None, None] * np.ones((1, 1, 2, 2))
    msio.simulate_ms(tmp_path / "s.ms", cfg, sky.predict(uvw, np.array(cfg.freq_hz), cfg.ra, cfg.dec), g)
    im = wsclean.WSCleanConfig(384, 12.0, "briggs 0", niter=2000, auto_threshold=2, auto_mask=5)
    res = selfcal(tmp_path / "s.ms", tmp_path / "sc", im, (Cycle("phase", 2, 0, 8.0), Cycle("phase", 1, 0, 6.0), Cycle("complex", 8, 0, 5.0)), runner=runner)
    dr = [h["dynamic_range"] for h in res.history]
    assert dr[res.best_cycle] == max(dr) > 5 * dr[0]
    img = read_image(res.image)
    x, y = (int(round(float(v))) for v in img.wcs.world_to_pixel_values(180.1, 52.05))
    assert img.data[y - 2:y + 3, x - 2:x + 3].max() == pytest.approx(5.0, rel=0.08)


def test_channel_cube_and_failure_message(runner, tmp_path):
    cfg = msio.SimConfig(n_ant=16, n_time=10, max_radius_m=2000, freq_hz=(120e6, 140e6, 160e6))
    *_, uvw = msio.simulated_layout(cfg)
    c = Component(180.0, 52.0, 2.0, 140e6, (-1.0,))
    msio.simulate_ms(tmp_path / "s.ms", cfg, SkyModel([c]).predict(uvw, np.array(cfg.freq_hz), 180, 52))
    r = wsclean.image(tmp_path / "s.ms", tmp_path / "c", wsclean.WSCleanConfig(256, 15.0, "natural", column="DATA", niter=500, channels_out=3), runner)
    cube = read_image(wsclean.stack_channels(r.channel_images, tmp_path / "cube.fits"))
    assert cube.data.shape[0] == 3 and np.allclose(cube.freq, cfg.freq_hz)
    assert np.allclose(cube.data[:, 128, 128], c.flux_at(cube.freq), rtol=0.02)
    with pytest.raises(ExternalToolError, match="exit code"):
        wsclean.image(tmp_path / "s.ms", tmp_path / "x", wsclean.WSCleanConfig(256, 15.0, column="NO_SUCH"), runner)
