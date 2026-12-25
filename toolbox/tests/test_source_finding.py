from __future__ import annotations

import numpy as np
import pytest
from astropy.table import Table
from scipy.signal import fftconvolve

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import Beam, RadioImage, gaussian_kernel, make_wcs
from achird_radio.source_finding import catalog, completeness, gaussfit, pybdsf
from achird_radio.source_finding.background import rms_map
from achird_radio.source_finding.catalog import QualityFlag

BEAM = Beam(18.0, 12.0, 30.0)


def noise_image(n=512, cell=3.0, sigma=1e-3, seed=0, beam=BEAM) -> RadioImage:
    """Noise with the correlation of the beam, as in a natural-weighted dirty image."""
    from astropy.io import fits

    w = make_wcs(180.0, 45.0, n, cell)
    k = gaussian_kernel(beam.covariance() / 2, w)  # the autocorrelation of this kernel is the beam
    x = fftconvolve(np.random.default_rng(seed).normal(size=(n, n)), k, mode="same")
    h = fits.Header()
    h["SYNTHET"] = True
    return RadioImage(x * sigma / x.std(), w, h, beam, np.array([144e6]), "Jy/beam")


def table(ra, dec, peak, maj=None, mnr=None, pa=None):
    n = len(ra)
    f = lambda v, d: np.full(n, d) if v is None else np.asarray(v, float)  # noqa: E731
    return Table({"ra": ra, "dec": dec, "peak_flux": peak, "maj": f(maj, BEAM.maj), "min": f(mnr, BEAM.min), "pa": f(pa, BEAM.pa)})


def grid_positions(img, step=64, jitter=0):
    n = img.data.shape[0]
    y, x = (a.ravel().astype(float) for a in np.mgrid[step // 2:n:step, step // 2:n:step])
    r = np.random.default_rng(jitter)
    x, y = x + r.uniform(-.5, .5, x.size), y + r.uniform(-.5, .5, y.size)
    return img.wcs.pixel_to_world_values(x, y)


def test_rms_map_follows_a_gradient_and_ignores_sources():
    r = np.random.default_rng(0)
    g = np.linspace(1, 3, 400)[None, :] * np.ones((400, 1))
    d = r.normal(size=(400, 400)) * g
    d[100:104, 100:104] += 500
    bg, rms = rms_map(d, 80)
    assert np.abs(rms / g - 1).max() < 0.15 and abs(np.mean(rms / g) - 1) < 0.02 and np.abs(bg).max() < 0.5


def test_fit_recovers_a_resolved_source_and_deconvolves_it():
    img = noise_image(sigma=1e-5)
    true = Beam.from_covariance(BEAM.covariance() + Beam(25.0, 10.0, 80.0).covariance())
    img.data = img.data + gaussfit.model_image(table([180.02], [45.03], [0.1], [true.maj], [true.min], [true.pa]), img)
    t = gaussfit.find_sources(img, gaussfit.FinderConfig(peak_sigma=6))  # this noise field has a 4.8 sigma peak
    assert len(t) == 1
    r = t[0]
    assert float(r["ra"]) == pytest.approx(180.02, abs=1e-5) and float(r["dec"]) == pytest.approx(45.03, abs=1e-5)
    assert r["total_flux"] == pytest.approx(0.1 * true.maj * true.min / (18 * 12), rel=2e-3)
    assert (r["dc_maj"], r["dc_min"], r["dc_pa"]) == pytest.approx((25, 10, 80), rel=0.02)
    assert QualityFlag(int(r["flag"])) == QualityFlag.RESOLVED and t.meta["synthetic"]


def test_condon_errors_describe_the_real_scatter():
    """Pulls of position, flux and size over many noise realisations must have unit width."""
    pulls = []
    for seed in range(8):
        img = noise_image(seed=seed, sigma=1e-3)
        ra, dec = grid_positions(img, jitter=seed)
        img.data = img.data + gaussfit.model_image(table(ra, dec, np.full(len(ra), 0.02)), img)
        t = gaussfit.find_sources(img, gaussfit.FinderConfig(max_gauss=1), rms=np.full(img.data.shape, 1e-3), background=np.zeros(img.data.shape))
        m = catalog.match(table(ra, dec, np.ones(len(ra))), t, 10)
        i, s = np.asarray(m["index_a"]), t[np.asarray(m["index_b"])]
        assert len(m) >= 0.98 * len(ra)
        pulls.append(np.c_[(s["ra"].value - ra[i]) * np.cos(np.radians(45)) * 3600 / s["e_ra"].value, (s["dec"].value - dec[i]) * 3600 / s["e_dec"].value,
                           (s["peak_flux"].value - 0.02) / s["e_peak_flux"].value, (s["total_flux"].value - 0.02) / s["e_total_flux"].value,
                           (s["maj"].value - 18) / s["e_maj"].value])
    p = np.concatenate(pulls)
    w = 1.4826 * np.median(np.abs(p - np.median(p, 0)), 0)
    print("pull widths", w, "medians", np.median(p, 0))
    assert np.all(np.abs(w - 1) < 0.1)


def test_blend_is_split_and_flagged():
    img = noise_image(sigma=1e-4)
    img.data = img.data + gaussfit.model_image(table([180.0, 180.0], [45.0, 45.0 + 26 / 3600], [0.05, 0.03]), img)
    t = gaussfit.find_sources(img, gaussfit.FinderConfig(peak_sigma=6))
    assert len(t) == 2 and all(int(f) & QualityFlag.COMPLEX for f in t["flag"])
    assert sorted(t["total_flux"].value) == pytest.approx([0.03, 0.05], rel=0.05)


def test_empty_image_and_bad_input():
    img = noise_image(n=256)
    assert len(gaussfit.find_sources(img, gaussfit.FinderConfig(peak_sigma=8))) == 0
    with pytest.raises(InvalidDataError, match="only"):
        gaussfit.find_sources(img.replace(beam=Beam(6, 5, 0)))
    with pytest.raises(InvalidDataError, match="convert it"):
        gaussfit.find_sources(img.replace(unit="K"))


def test_matching_counts_chance_matches():
    r = np.random.default_rng(1)
    n = 3000
    ra, dec = 180 + r.uniform(-.5, .5, n) / np.cos(np.radians(45)), 45 + r.uniform(-.5, .5, n)
    a = table(ra, dec, np.ones(n))
    b = table(180 + r.uniform(-.5, .5, n) / np.cos(np.radians(45)), 45 + r.uniform(-.5, .5, n), np.ones(n))
    m = catalog.match(a, b, 10)
    assert abs(len(m) - m.meta["expected_false"]) < 4 * np.sqrt(m.meta["expected_false"])
    m = catalog.match(a, table(ra + 1 / 3600, dec, np.ones(n)), 5)
    assert len(m) > 0.99 * n
    with pytest.raises(InvalidDataError):
        catalog.match(a, b, 60)


def test_spectra():
    a, e = catalog.spectral_index(1.0, 0.1, 144e6, 0.2, 0.01, 1.4e9)
    L = np.log(144 / 1400)
    assert a == pytest.approx(np.log(5) / L) and e == pytest.approx(np.hypot(0.1, 0.05) / abs(L))
    assert np.isnan(catalog.spectral_index(-1.0, 0.1, 1e8, 0.2, 0.01, 1e9)[0])
    nu = np.array([54, 144, 325, 1400]) * 1e6
    r = np.random.default_rng(0)
    s = np.array([1.0 * (nu / 300e6) ** -0.8] * 4000)
    obs = s * (1 + 0.05 * r.normal(size=s.shape))
    t = catalog.fit_spectra(nu, obs, 0.05 * s, nu0=300e6)
    assert np.mean(t["alpha"]) == pytest.approx(-0.8, abs=0.003) and np.std(t["alpha"]) == pytest.approx(np.mean(t["e_alpha"]), rel=0.06)
    assert np.mean(t["chi2"]) == pytest.approx(2, rel=0.1)
    obs[0, :3] = [np.nan, -1, 0.5]
    t = catalog.fit_spectra(nu, obs[:1], 0.05 * s[:1], curvature=True)
    assert np.isnan(t["alpha"][0]) and t["n_dropped"][0] == 1


def test_systematics_flags_and_files(tmp_path):
    img = noise_image(sigma=1e-4)
    img.data = img.data + gaussfit.model_image(table([180.0, 180.03], [45.0, 45.0], [0.5, 0.002]), img)
    t = gaussfit.find_sources(img, gaussfit.FinderConfig(peak_sigma=6))
    f = catalog.flag_near_bright(t, 120)
    assert sorted(bool(int(x) & QualityFlag.NEAR_BRIGHT) for x in f["flag"]) == [False, True]
    s = catalog.with_systematics(t, 0.1, 0.2)
    assert np.all(s["e_total_flux_all"].value >= 0.1 * s["total_flux"].value)
    for name in ("c.ecsv", "c.fits", "c.vot"):
        b = catalog.read_catalog(catalog.write_catalog(t, tmp_path / name))
        assert np.allclose(b["total_flux"].value if hasattr(b["total_flux"], "value") else b["total_flux"], t["total_flux"].value)
    assert catalog.write_regions(t, tmp_path / "r.reg").read_text(encoding="utf-8").count("ellipse") == 2


def test_completeness_curve():
    img = noise_image(n=768, sigma=1e-3, seed=3)
    r = completeness.measure(img, (2e-3, 2e-2), n_bins=6, n_per_bin=60, per_image=60, seed=1)
    c = np.asarray(r.bins["completeness"])
    assert c[0] < 0.3 and c[-1] > 0.95 and np.all(r.bins["ci_lo"] <= c) and np.all(c <= r.bins["ci_hi"])
    half = r.level(0.5)
    assert 4e-3 < half < 6.5e-3  # a 5 sigma peak threshold gives 50 % near 5 mJy
    assert np.asarray(r.bins["median_flux_ratio"])[-1] == pytest.approx(1, abs=0.05)


def test_pybdsf_agrees_with_the_built_in_finder(tmp_path):
    pytest.importorskip("bdsf")
    img = noise_image(n=512, sigma=1e-3, seed=4)
    ra, dec = grid_positions(img, 100)
    flux = np.geomspace(0.015, 0.5, len(ra))
    img.data = img.data + gaussfit.model_image(table(ra, dec, flux), img)
    p = img.write(tmp_path / "f.fits")
    r = pybdsf.run(p, tmp_path / "b", pybdsf.PyBDSFConfig(rms_box=(120, 40), adaptive_rms_box=False, ncores=1))
    g = gaussfit.find_sources(img)
    m = catalog.match(g, r.sources, 6)
    assert len(r.sources) == len(ra) and len(m) == len(ra)
    a, b = g[np.asarray(m["index_a"])], r.sources[np.asarray(m["index_b"])]
    assert np.allclose(a["total_flux"].value, b["total_flux"].value, atol=3 * b["e_total_flux"].value)
    assert np.median(a["total_flux"].value / b["total_flux"].value) == pytest.approx(1, abs=0.02)
    ratio = a["e_total_flux"].value / b["e_total_flux"].value
    print("error ratio", np.percentile(ratio, [0, 50, 100]))
    assert 0.6 < np.median(ratio) < 1.6
    assert {"rms", "model", "residual", "srl", "gaul"} <= set(r.products) and r.sources.meta["synthetic"]


def test_pybdsf_without_sources(tmp_path):
    pytest.importorskip("bdsf")
    p = noise_image(n=256, seed=5).write(tmp_path / "e.fits")
    r = pybdsf.run(p, tmp_path / "b", pybdsf.PyBDSFConfig(thresh_pix=9, rms_box=(60, 20), adaptive_rms_box=False, ncores=1))
    assert len(r.sources) == 0 and "total_flux" in r.sources.colnames


def test_pybdsf_handles_complex_sources(tmp_path):
    """Bent and ring-shaped sources use a part of PyBDSF 1.14.1 that fails with NumPy 2.5. A real LoTSS image showed it."""
    pytest.importorskip("bdsf")
    img = noise_image(256)
    a = np.linspace(0, 1.6 * np.pi, 40)
    ra, dec = img.wcs.pixel_to_world_values(128 + 26 * np.cos(a), 128 + 26 * np.sin(a))
    img.data = img.data + gaussfit.model_image(table(ra, dec, np.full(40, 0.02)), img)
    p = img.write(tmp_path / "ring.fits")
    s = pybdsf.run(p, tmp_path / "b", pybdsf.PyBDSFConfig(rms_box=(80, 30), adaptive_rms_box=False, ncores=1)).sources
    assert np.sum(s["total_flux"]) == pytest.approx(40 * 0.02, rel=0.1)


def test_resolved_sources_in_a_blurred_image():
    """Calibration errors blur real survey images, so total/peak of point sources is above 1. A comparison with the restoring beam calls them all resolved."""
    r = np.random.default_rng(1)
    n, blur = 4000, 1.21
    s = 5e-4 * r.random(n) ** (-1 / 1.1)
    size = np.where(r.random(n) < 0.2, 5 + r.exponential(4.0, n), 0.0)
    rms = 7e-5
    peak = s / blur / (1 + size**2 / 43) + rms * r.normal(size=n)
    k = peak > 5 * rms
    t = Table({"peak_flux": peak, "total_flux": s + 1.2 * rms * r.normal(size=n), "rms": np.full(n, rms)})[k]
    q = catalog.resolved_sources(t)
    assert q.point_ratio == pytest.approx(blur, abs=0.03) and q.e_point_ratio < 0.03
    point, bright = size[k] == 0, peak[k] > 20 * rms
    assert q.resolved[point].mean() < 0.02  # false
    assert q.resolved[~point & bright].mean() > 0.9  # found
    with pytest.raises(InvalidDataError, match="at least 50"):
        catalog.resolved_sources(t[:20])
