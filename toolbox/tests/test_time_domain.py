from __future__ import annotations

import numpy as np
import pytest
from astropy.io import fits
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.source_finding.gaussfit import find_sources, model_image
from achird_radio.time_domain import filterbank as F
from achird_radio.time_domain import imageseries as I
from achird_radio.time_domain import singlepulse as S
from test_source_finding import BEAM, noise_image, table


@pytest.fixture(scope="module")
def series():
    """16 epochs, 24 constant sources, one variable, one transient, and a different flux scale per epoch."""
    r = np.random.default_rng(0)
    base = noise_image(n=512, seed=100)
    y, x = (a.ravel().astype(float) for a in np.mgrid[60:480:90, 60:480:90])
    ra, dec = base.wcs.pixel_to_world_values(x, y)
    flux = np.geomspace(0.04, 0.4, len(ra))
    scale = 1 + 0.08 * r.normal(size=16)
    mjd = 60000 + np.arange(16) * 7.0
    var = 0.1 * (1 + 0.5 * np.sin(np.arange(16)))
    imgs = []
    for k in range(16):
        img = noise_image(n=512, seed=200 + k)
        f = flux.copy()
        f[12] = var[k]
        m = model_image(table(ra, dec, f), img)
        if k == 9:
            m = m + model_image(table([180.0 + 0.055], [45.05], [0.02]), img)
        imgs.append(img.replace(data=(img.data + m) * scale[k]))
    return imgs, mjd, ra, dec, flux, scale


def test_flux_scale_alignment_and_variability(series):
    imgs, mjd, ra, dec, _flux, scale = series
    lc = I.build(imgs, mjd, ra, dec)
    raw = I.variability(lc)
    assert np.median(raw["eta"]) > 5  # the scale errors make every source look variable
    al = I.align_flux_scale(lc)
    g = al.scale * scale
    assert np.std(g / g.mean()) < 0.006
    t = I.variability(al)
    con = np.arange(len(ra)) != 12
    assert 0.6 < np.median(t["eta"][con]) < 1.4
    sel = I.select_variables(t)
    assert list(np.nonzero(sel)[0]) == [12]
    assert t["m_debiased"][12] == pytest.approx(0.5 / np.sqrt(2), rel=0.15)
    assert list(al.to_achird(12).columns) == ["time", "flux", "flux_err"]


def test_transient_search(series):
    imgs, mjd, ra, dec, *_ = series
    ref = table(ra, dec, np.ones(len(ra)))
    t = I.find_transients(imgs, mjd, ref, threshold=6)
    assert len(t) == 1 and t["epoch"][0] == 9 and t["n_epochs_detected"][0] == 1 and t["max_other_snr"][0] < 5
    assert t["ra"][0] == pytest.approx(180.055, abs=1 / 3600) and "not confirmed" in t.meta["status"]
    assert len(I.find_transients(imgs[:2], mjd[:2], ref, threshold=7)) == 0


def test_surface_density_and_structure_function():
    assert I.surface_density(0, 10.0, 11)[2] == pytest.approx(2.996 / 100, rel=1e-3)
    d, lo, hi = I.surface_density(4, 1.0, 2)
    assert d == 4 and (lo, hi) == pytest.approx((1.090, 10.24), rel=1e-3)  # Gehrels (1986)
    r = np.random.default_rng(0)
    walk = 10 + np.cumsum(r.normal(0, 0.1, 400))
    lc = I.LightCurves(np.zeros(1), np.zeros(1), np.arange(400.0), (walk + r.normal(0, 0.05, 400))[None], np.full((1, 400), 0.05))
    s = I.structure_function(lc, 0)
    assert np.polyfit(np.log(s["lag_day"][:6]), np.log(s["sf"][:6]), 1)[0] == pytest.approx(1, abs=0.3)


def test_dispersion_constants_and_plan():
    assert S.dispersion_delay(1.0, 1000.0) == pytest.approx(4.149e-3, rel=1e-3)
    fb = S.simulate(n_time=4096)
    p = S.dm_plan(fb, 1000)
    assert p[0] == 0 and p[-1] >= 1000 and np.all(np.diff(p) > 0) and 30 < len(p) < 3000


def test_injected_pulses_are_recovered_with_the_right_values():
    fb = S.simulate(n_time=8192, seed=1)
    plan = S.dm_plan(fb, 600)
    for dm, w, snr, t0 in ((350.0, 0.008, 20.0, 6.0), (120.0, 0.002, 15.0, 3.0)):
        t = S.search(S.inject_pulse(fb, dm, t0, w, snr), plan)
        assert len(t) == 1 and t.meta["synthetic"]
        assert t["dm"][0] == pytest.approx(dm, abs=8) and t["time_s"][0] == pytest.approx(t0, abs=0.01)
        assert 0.6 * snr < t["snr"][0] < 1.2 * snr and t["snr_dm0"][0] < 5
    noise = S.search(fb, plan)
    assert len(noise) == 0 and noise.meta["expected_false"] < 0.01


def test_search_efficiency():
    """Average fraction of the ideal S/N that the search recovers. Measured: 0.82 at 2 ms and 0.89 at 4-8 ms, lost to boxcars, sampling, DM steps and the zero-DM filter."""
    eff = []
    for seed in range(8):
        fb = S.simulate(n_time=4096, seed=seed)
        for w in (0.002, 0.008):
            t = S.search(S.inject_pulse(fb, 120.0, 3.0 + 4e-4 * seed, w, 20.0), S.dm_plan(fb, 200), S.SearchConfig(threshold=6))
            eff.append(t["snr"].max() / 20)
    assert 0.78 < np.mean(eff) < 0.95


def test_interference_is_removed():
    fb = S.simulate(n_time=8192, seed=2)
    d = fb.data.copy()
    d[:, 4000:4005] += 20  # broadband, undispersed
    d[100:104] += 80 * np.sin(np.arange(8192) / 50)  # narrowband
    bad = F.Filterbank(d, fb.freq, fb.tsamp, header=fb.header)
    t = S.search(S.inject_pulse(bad, 300, 8.0, 0.006, 20), S.dm_plan(fb, 500))
    assert t.meta["masked_channels"] >= 4 and len(t) == 1 and t["dm"][0] == pytest.approx(300, abs=8)
    with pytest.raises(InvalidDataError, match="longer than the data"):
        S.search(fb, np.array([0, 1e5]))


def test_sigproc_round_trip_and_partial_read(tmp_path):
    fb = S.simulate(n_chan=64, n_time=1000)
    p = F.write_sigproc(tmp_path / "a.fil", fb)
    b = F.read_sigproc(p)
    assert np.array_equal(b.data, np.rint(fb.data)) and np.allclose(b.freq, fb.freq) and b.synthetic
    c = F.read_sigproc(p, 100, 50)
    assert np.array_equal(c.data, b.data[:, 100:150]) and c.tstart_mjd == pytest.approx(60000 + 100 * fb.tsamp / 86400)
    (tmp_path / "bad.fil").write_bytes(b"\x05\x00\x00\x00hello")
    with pytest.raises(InvalidDataError, match="not a SIGPROC"):
        F.read_sigproc(tmp_path / "bad.fil")


@pytest.mark.parametrize("nbits", [1, 2, 4, 8])
def test_psrfits_bits_scales_and_weights(tmp_path, nbits):
    r = np.random.default_rng(0)
    ns, nc, nsub = 64, 16, 3
    v = r.integers(0, 2**nbits, (nsub, ns, nc)).astype(np.uint8)
    n = 8 // nbits
    packed = np.zeros((nsub, ns * nc // n), np.uint8)
    for i in range(n):
        packed |= v.reshape(nsub, -1)[:, i::n] << (nbits * (n - 1 - i))
    wt = np.ones((nsub, nc), np.float32)
    wt[:, 3] = 0
    cols = [fits.Column("DAT_FREQ", f"{nc}D", array=np.tile(1500.0 - np.arange(nc), (nsub, 1))), fits.Column("DAT_WTS", f"{nc}E", array=wt),
            fits.Column("DAT_OFFS", f"{nc}E", array=np.full((nsub, nc), 2.0)), fits.Column("DAT_SCL", f"{nc}E", array=np.full((nsub, nc), 0.5)),
            fits.Column("DATA", f"{packed.shape[1]}B", array=packed)]
    h = fits.BinTableHDU.from_columns(cols, name="SUBINT")
    h.header.update(NBITS=nbits, NCHAN=nc, NPOL=1, NSBLK=ns, TBIN=2.048e-3, POL_TYPE="AA+BB")
    p = fits.PrimaryHDU()
    p.header.update(OBS_MODE="SEARCH", STT_IMJD=59000, STT_SMJD=43200, STT_OFFS=0.0, SRC_NAME="x")
    fits.HDUList([p, h]).writeto(tmp_path / "a.fits")
    fb = F.read_psrfits(tmp_path / "a.fits", 1, 1)
    want = v[1].T * 0.5 + 2.0
    want[3] = 0
    assert np.allclose(fb.data, want) and fb.tstart_mjd == pytest.approx(59000.5 + 64 * 2.048e-3 / 86400)


def test_empty_reference_catalogue(series):
    imgs, mjd, *_ = series
    t = I.find_transients(imgs[8:11], mjd[8:11], Table(names=("ra", "dec")), threshold=8)
    assert len(t) >= 25 and max(t["n_epochs_detected"]) == 3
    assert BEAM.maj == 18 and len(find_sources(imgs[0])) >= 25
