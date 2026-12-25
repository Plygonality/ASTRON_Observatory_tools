from __future__ import annotations

import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.io import fits

from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import Beam, RadioImage, gaussian_kernel, make_wcs, read_image
from achird_radio.spectral import cube as C
from achird_radio.spectral import linefit, physical, pv, stacking

BEAM = Beam(30.0, 20.0, 20.0)


def cube(nchan=60, n=96, cell=6.0, sigma=1e-3, seed=0, dv=5.0, beams=None):
    from scipy.signal import fftconvolve

    w = make_wcs(150.0, 60.0, n, cell)
    k = gaussian_kernel(BEAM.covariance() / 2, w)
    x = fftconvolve(np.random.default_rng(seed).normal(size=(nchan, n, n)), k[None], mode="same", axes=(1, 2))
    h = fits.Header()
    h["SYNTHET"] = True
    v = (np.arange(nchan) - nchan // 2) * dv * 1e3
    return RadioImage(x * sigma / x.std(), w, h, BEAM, U.HI_REST_HZ * (1 - v / U.C), "Jy/beam", beams=beams)


def test_moments_values_and_errors():
    """Many realisations of one line profile: the moments must be unbiased and their errors must match the scatter."""
    c = cube(n=192, sigma=1e-3)
    v = C.velocity(c)
    assert v[30] == pytest.approx(0, abs=1e-6) and v[31] - v[30] == pytest.approx(5.0)
    line = 0.02 * np.exp(-0.5 * ((v - 12) / 15) ** 2)
    c.data = c.data + line[:, None, None]
    mask = np.zeros(c.data.shape, bool)
    mask[np.abs(v - 12) < 50] = True
    m = C.moments(c, mask=mask, rms=np.full(60, 1e-3), max_bytes=2e6)
    s = np.s_[10:-10:5, 10:-10:5]
    for a, e, true in ((m.m0.data, m.e0, 0.02 * 15 * np.sqrt(2 * np.pi)), (m.m1.data, m.e1, 12.0), (m.m2.data, m.e2, 15.0)):
        pull = (a[s] - true) / e[s]
        assert abs(np.median(pull)) < 0.25 and np.std(pull) == pytest.approx(1, abs=0.15)
    whole = C.moments(c, mask=mask, rms=np.full(60, 1e-3))
    assert np.allclose(whole.m1.data, m.m1.data, equal_nan=True)


def test_contsub_and_blanked_channels():
    c = cube(sigma=1e-5)
    x = np.linspace(-1, 1, 60)
    line = np.zeros(60)
    line[25:35] = 0.01
    c.data = c.data + (0.5 + 0.1 * x + line)[:, None, None]
    c.data[3, :40] = np.nan  # a different set of good channels in part of the field
    sub, cont = C.contsub(c, slice(25, 35), order=1, max_bytes=1e6)
    assert np.nanmax(np.abs(sub.data - line[:, None, None])) < 1e-4 and np.abs(cont.data - 0.5).max() < 1e-4
    with pytest.raises(InvalidDataError, match="line-free"):
        C.contsub(c, slice(0, 58), order=1)


def test_common_beam_conserves_flux():
    beams = [Beam(30.0 - 0.1 * i, 20.0 - 0.1 * i, 20.0) for i in range(5)]
    c = cube(nchan=5, sigma=0.0 + 1e-12, beams=beams)
    for i, b in enumerate(beams):
        k = gaussian_kernel(b.covariance(), c.wcs)
        h = k.shape[0] // 2
        c.data[i, 48 - h:48 + h + 1, 48 - h:48 + h + 1] += k
    out = C.to_common_beam(c)
    assert out.beams is None and np.allclose(out.data[:, 48, 48], 1.0, atol=2e-3)
    assert np.allclose(out.data.sum((1, 2)) / out.pixels_per_beam, 1.0, atol=5e-3)


def test_source_mask_finds_a_line_and_rejects_noise():
    c = cube(seed=2)
    v = C.velocity(c)
    k = gaussian_kernel(BEAM.covariance() * 1.5, c.wcs)
    h = k.shape[0] // 2
    prof = 0.006 * np.exp(-0.5 * ((v - 20) / 20) ** 2)
    c.data[:, 50 - h:50 + h + 1, 40 - h:40 + h + 1] += prof[:, None, None] * k
    # Without the comparison with negative peaks, one noise peak above 5 sigma is expected in a cube of this size, because nine scales are searched
    lab, m = C.source_mask(c, threshold=5, reliability=1.2)
    assert lab.max() == 1 and m[34, 50, 40]
    f, e = C.spectrum(c, lab.any(0))
    true = 0.006 * 20 * np.sqrt(2 * np.pi) * 1.5
    assert np.sum(f) * 5 == pytest.approx(true, abs=4 * np.sqrt(np.sum(e**2)) * 5)
    assert sum(C.source_mask(cube(seed=k), threshold=5, reliability=1.2)[0].max() for k in range(5, 11)) <= 1


def test_noise_that_grows_towards_the_edge_is_not_emission():
    c = cube(nchan=200, seed=3)
    yy, xx = np.mgrid[:96, :96] - 47.5
    true = np.where(np.hypot(yy, xx) < 46, np.exp(np.hypot(yy, xx) ** 2 / (2 * 28.0**2)), np.nan)  # corrected for a primary beam: 3.9 times the noise at the edge
    level = c.data[:, np.isfinite(true)].std()
    c.data = c.data * true
    n = C.noise_model(c)
    ratio = (n.pattern * np.median(n.channel) / (level * true))[np.isfinite(true)]
    assert np.median(ratio) == pytest.approx(1, abs=0.02) and np.percentile(np.abs(ratio - 1), 95) < 0.12
    assert C.source_mask(c, threshold=5)[1].mean() < 2e-3  # blank corners are not counted in the noise either
    assert C.source_mask(c, threshold=5, rms=C.channel_rms(c))[1].mean() > 0.01  # one noise value per channel takes the edge for emission
    f, e = C.spectrum(c, np.hypot(yy, xx) < 40)
    assert 0.78 < np.std(f / e) < 1.1  # 0.91 on average over many seeds, with a scatter of 0.04: the errors are slightly generous


def test_pv_slice_shows_rotation():
    c = cube(nchan=80, sigma=1e-6)
    v = C.velocity(c)
    y, x = np.mgrid[:96, :96]
    east = -(x - 48) * 6.0
    c.data = c.data + np.exp(-0.5 * ((v[:, None, None] - 0.5 * east) / 6) ** 2) * np.exp(-0.5 * ((y - 48) * 6 / 60.0) ** 2)
    s = pv.pv_slice(c, pv.path_from_center(SkyCoord(150, 60, unit="deg"), 90.0, 300.0), width_arcsec=20)
    off = s.offset - 150.0
    peak = s.velocity[np.nanargmax(s.data, 0)]
    assert np.abs(peak - 0.5 * off).max() < 5.0 and np.polyfit(off, peak, 1)[0] == pytest.approx(0.5, abs=0.02)


def test_line_fit_selects_components(tmp_path):
    r = np.random.default_rng(0)
    x = np.arange(-200, 200, 4.0)
    two = linefit.gaussians(x, np.array([1.0, -40, 10, 0.6, 50, 20]))
    f = [linefit.fit_spectrum(x, y + 0.05 * r.normal(size=len(x)), np.full(len(x), 0.05), 3) for y in [two] * 100]
    assert np.mean([a["n"] == 2 for a in f]) > 0.95
    good = [a for a in f if a["n"] == 2]
    p, e = np.array([a["p"] for a in good]), np.array([a["e"] for a in good])
    # sorted by amplitude times width: the broad component (0.6 x 20) comes first
    pull = (p - np.array([0.6, 50, 20, 1.0, -40, 10])) / e
    assert np.all(np.abs(pull.std(0) - 1) < 0.25) and np.all(np.abs(pull.mean(0)) < 0.35)
    empty = [linefit.fit_spectrum(x, 0.05 * r.normal(size=len(x)), np.full(len(x), 0.05), 3)["n"] for _ in range(300)]
    assert np.mean(np.array(empty) > 0) < 0.02


def test_cube_fit_same_result_for_all_backends():
    c = cube(nchan=40, n=24)
    v = C.velocity(c)
    c.data = c.data + (0.02 * np.exp(-0.5 * ((v - 10) / 12) ** 2))[:, None, None]
    a = linefit.fit_cube(c, backend="serial", batch=64)
    b = linefit.fit_cube(c, backend="processes", workers=2, batch=100)
    assert np.array_equal(a.params, b.params, equal_nan=True) and np.mean(a.n == 1) > 0.98
    assert np.median(a.flux()[0]) == pytest.approx(0.02 * 12 * np.sqrt(2 * np.pi), rel=0.02)


def test_stack_recovers_a_line_below_the_noise():
    r = np.random.default_rng(0)
    n = 400
    vs = r.uniform(3000, 7000, n)
    v = np.arange(0, 10000, 20.0)
    spec = [0.2 * np.exp(-0.5 * ((v - s) / 80) ** 2) + r.normal(size=len(v)) for s in vs]
    st = stacking.stack_spectra([v] * n, spec, np.ones(n), vs)
    k = np.abs(st.x) < 200
    assert np.sum(st.mean[k]) * 20 == pytest.approx(0.2 * 80 * np.sqrt(2 * np.pi), abs=4 * np.sqrt(np.sum(st.error[k] ** 2)) * 20)
    assert st.mean[len(st.x) // 2] > 3 * st.error[len(st.x) // 2]
    assert np.median(st.error / st.noise) == pytest.approx(1, abs=0.1) and np.abs(st.control / st.noise).max() < 5
    with pytest.raises(InvalidDataError, match="channel width"):
        stacking.stack_spectra([v] * n, spec, np.ones(n), vs, dv=5)


def test_image_stack():
    r = np.random.default_rng(0)
    from scipy.signal import fftconvolve

    w = make_wcs(150, 60, 1200, 6.0)
    k = gaussian_kernel(BEAM.covariance(), w)
    x, y = r.integers(60, 1140, (2, 900))
    d = np.zeros((1200, 1200))
    np.add.at(d, (y, x), 0.5)
    noise = fftconvolve(r.normal(size=d.shape), gaussian_kernel(BEAM.covariance() / 2, w), mode="same")
    img = RadioImage(fftconvolve(d, k, mode="same") + noise / noise.std(), w, fits.Header(), BEAM, np.array([1.4e9]))
    ra, dec = w.pixel_to_world_values(x, y)
    s = stacking.stack_images(img, ra, dec)
    peak = s.mean[15, 15] - np.median(np.r_[s.mean[0], s.mean[-1]])
    assert peak == pytest.approx(0.5, abs=4 * s.error[15, 15]) and s.error[15, 15] == pytest.approx(s.noise[15, 15], rel=0.25)
    assert abs(s.control[15, 15] - np.median(s.control)) < 5 * s.error[15, 15]


def test_physical_constants():
    assert physical.hi_mass(1.0, 1.0) == pytest.approx(49.7, rel=2e-3)  # Meyer et al. 2017
    assert physical.hi_mass_velocity(1.0, 1.0) == pytest.approx(2.356e5, rel=2e-3)
    assert physical.hi_column_density(1.0, Beam(1.0, 1.0)) == pytest.approx(1.10e24, rel=6e-3)
    v = np.linspace(-200, 200, 401)
    w, c = physical.line_width(v, np.exp(-0.5 * ((v - 7) / 30) ** 2))
    assert w == pytest.approx(30 * 2.3548, rel=1e-3) and c == pytest.approx(7, abs=0.01)


def test_dask_and_spectral_cube_bridges(tmp_path):
    pytest.importorskip("spectral_cube")
    c = cube(nchan=8, n=32)
    p = c.write(tmp_path / "c.fits")
    assert np.allclose(C.to_dask(p).std().compute(), np.std(c.data), rtol=1e-5)
    assert C.to_spectral_cube(p).shape == (8, 32, 32)


def test_automatic_continuum_subtraction():
    """A rotating disc that fills half of the channels, on top of sloping continuum sources."""
    from achird_radio.core.simulate import convolve, rotating_disc

    c = cube(nchan=70, sigma=1e-3)
    v = C.velocity(c)
    disc = rotating_disc(c.replace(data=c.data[0]), v, 12.0, 30.0, 110.0, 0.0, 60.0, 40.0)
    m = np.zeros(c.data.shape[1:])
    m[30, 25], m[50, 46] = 0.1, 0.03
    cont = convolve(m, c)
    noisy = c.replace(data=c.data + disc + cont * (1 + 0.05 * np.linspace(-1, 1, 70))[:, None, None])
    line, k, mask = C.contsub_auto(noisy)
    resid = line.data - disc
    d = k.data - cont  # noise of 1 mJy over about 45 free channels: 0.15 mJy, a little more where the line takes channels away
    assert d.std() < 2.3e-4 and np.abs(d).max() < 5 * 2.3e-4 and resid[:, 28:33, 23:28].mean() == pytest.approx(0, abs=1.5e-4)
    region = disc.max(0) > 3e-4
    got = line.data[:, region].sum() * 5 / c.pixels_per_beam
    true = disc[:, region].sum() * 5 / c.pixels_per_beam
    assert got == pytest.approx(true, rel=0.05) and 0.02 < mask.mean() < 0.4


def test_continuum_subtraction_to_disk(tmp_path):
    c = cube(nchan=40, sigma=1e-3)
    p = c.write(tmp_path / "in.fits")
    line = slice(15, 25)
    a, ka = C.contsub(c, line)
    b, kb = C.contsub(read_image(p), line, path=tmp_path / "out.fits", max_bytes=2e6)
    np.testing.assert_allclose(b.data, a.data, atol=2e-9)
    np.testing.assert_allclose(kb.data, ka.data, atol=2e-9)
    assert b.beam == c.beam and np.allclose(b.freq, c.freq)
    with pytest.raises(InvalidDataError, match="overwrite"):
        C.contsub(read_image(p), line, path=p)


def test_noise_model_follows_a_steep_edge():
    """A small field whose noise rises steeply, like a single ALMA pointing after correction for the primary beam."""
    c = cube(nchan=400, n=64, seed=4)
    yy, xx = np.indices((64, 64)) - 31.5
    r = np.hypot(yy, xx)
    gain = np.where(r < 30, np.exp(r**2 / (2 * 17.5**2)), np.nan)
    c.data = c.data * gain
    n = C.noise_model(c)
    left = n.pattern / gain
    left /= np.nanmedian(left)
    assert np.nanmax(np.abs(left[r < 30] - 1)) < 0.12 and np.nanmedian(np.abs(left[r > 25][np.isfinite(left[r > 25])] - 1)) < 0.03
    assert C.noise_balance(c, n) == pytest.approx(1, abs=0.03)
    assert C.noise_balance(c, C.NoiseModel(C.channel_rms(c))) > 2


def _source(c, flux, v0=0.0, width=40.0, size=6.0):
    """Gaussian source with a Gaussian line; returns the cube without noise."""
    yy, xx = np.indices(c.data.shape[1:]) - np.array(c.data.shape[1:])[:, None, None] / 2
    shape = np.exp(-(yy**2 + xx**2) / (2 * size**2))
    v = C.velocity(c)
    line = np.exp(-0.5 * ((v - v0) / width) ** 2)
    s = line[:, None, None] * shape
    return s * flux / (s.sum() / c.pixels_per_beam * np.median(np.abs(np.diff(v))))


def test_artefacts_around_the_line_do_not_shift_the_continuum():
    """Negative bowls around bright emission, as in images of an interferometer without short spacings. Before the fix they entered the fit."""
    c = cube(nchan=200, n=80, seed=6)
    s = _source(c, 150.0)
    line = s.max((1, 2)) / s.max()
    yy, xx = np.indices((80, 80)) - 40
    bowl = -3e-3 * line[:, None, None] * np.exp(-((np.hypot(yy, xx) - 25) ** 2) / (2 * 6.0**2))
    c.data = (c.data + s + bowl).astype(np.float32)
    sub = C.contsub_auto(c, 1)[0]
    free = line < 1e-4
    offset = np.asarray(sub.data)[free].mean(0) / 1e-3  # in units of the noise of one voxel
    assert np.sqrt(np.mean(offset**2)) < 0.03


def test_injection_finds_the_bias_of_a_flux():
    """Voxels that were chosen because they are bright contain more positive than negative noise. The copies must show the same excess as the known noise of the simulation."""
    c0, flat = cube(nchan=100, n=80, seed=0), C.NoiseModel(np.full(100, 1e-3))
    source, noise, found = _source(c0, 8.0, width=25.0, size=8.0), [], []

    def find(x):
        return C.source_mask(x, 4.0, rms=flat, reliability=1.5, sample=300_000)[1]

    def flux(x):
        m = find(x)
        return float(np.where(m, x.data, 0).sum() / x.pixels_per_beam * 5.0) if m.any() else None

    for seed in range(6):
        c = cube(nchan=100, n=80, seed=100 + seed)
        only = np.asarray(c.data)
        c.data = (only + source).astype(np.float32)
        m = find(c)
        noise.append(only[m].sum() / c.pixels_per_beam * 5.0)
        found.append(C.injection_test(c, flat, m, ~m.any((1, 2)), flux(c), flux, 8, seed).mean())
    assert np.mean(noise) > 0.3  # there is something to find: 4 % of the flux
    assert np.mean(found) == pytest.approx(np.mean(noise), rel=0.35)
    with pytest.raises(InvalidDataError, match="without emission"):
        C.injection_test(c, flat, m, np.zeros(100, bool), 1.0, flux)


@pytest.mark.parametrize("missing,low,high", [(0.0, 0.95, 1.05), (0.4, 0.55, 0.65)])
def test_single_dish_shows_missing_flux(missing, low, high):
    from achird_radio.core.image import convolve_to_beam

    c = cube(nchan=100, n=96, sigma=1e-6)
    c.data = _source(c, 50.0)
    planes = [convolve_to_beam(c.replace(data=p, freq=c.freq[:1]), Beam(120.0, 120.0, 0.0)).data for p in c.data]
    v = C.velocity(c)
    dish = c.replace(data=np.array(planes) + (0.3 + 1e-4 * v)[:, None, None], beam=Beam(120.0, 120.0, 0.0))  # with a baseline that must be removed
    total = c.replace(data=(1 - missing) * c.data.sum(0) * 5.0, freq=c.freq[:1], unit="Jy/beam km/s")
    ratio, value, noise = C.single_dish_ratio(total, dish, U.HI_REST_HZ, (-120, 120), c.wcs.pixel_to_world(48, 48))
    assert low < ratio < high and value > 0 and noise < 0.01 * value
    with pytest.raises(InvalidDataError, match="too little"):
        C.single_dish_ratio(total, dish, U.HI_REST_HZ, (-300, 300), c.wcs.pixel_to_world(48, 48))
