"""Image pipeline against synthetic truth (regression thresholds are deliberately loose)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from astron.core.errors import InvalidDataError
from astron.pipeline import AnalysisConfig, analyze
from astron.validation.matching import match_positions


def test_detection_against_truth(epoch1_result, demo_dir):
    truth = pd.read_csv(demo_dir / "synthetic_field_epoch1_truth.csv")
    cat = epoch1_result.catalog
    m = match_positions(truth[["x", "y"]].to_numpy(), cat[["x_centroid", "y_centroid"]].to_numpy(), 5.0)
    truth["found"] = False
    truth.loc[m.truth_index, "found"] = True
    by = truth.groupby("kind")["found"].mean()
    assert by["star"] >= 0.9
    assert by["galaxy"] >= 0.85
    for kind in ("elongated_arc", "cosmic_ray", "hot_pixel", "saturated_star"):
        assert by[kind] == 1.0


def test_psf_measured_close_to_truth(epoch1_result):
    assert epoch1_result.run_record["psf_measurement"]["status"] == "MEASURED"
    assert epoch1_result.run_record["psf_fwhm_px_used"] == pytest.approx(2.5, rel=0.1)


def test_planted_anomalies_are_candidates(epoch1_result, demo_dir):
    truth = pd.read_csv(demo_dir / "synthetic_field_epoch1_truth.csv")
    c = epoch1_result.candidates
    planted = truth[truth["kind"].isin(["elongated_arc", "cosmic_ray", "hot_pixel"])]
    m = match_positions(planted[["x", "y"]].to_numpy(), c[["x_centroid", "y_centroid"]].to_numpy(), 5.0)
    assert m.n_matched == len(planted)


def test_catalog_columns_and_units(epoch1_result):
    cat = epoch1_result.catalog
    for col in ("x_centroid", "y_centroid", "ra", "dec", "snr", "segment_flux", "aper_flux", "x_err_px", "anomaly_rank"):
        assert col in cat
    assert np.isfinite(cat["ra"]).all()
    ranked = cat["anomaly_rank"].notna()
    assert cat.loc[ranked, "anomaly_rank"].between(0, 100).all()
    assert (cat.loc[ranked, "rank_status"] == "RANKED").all()
    assert cat.loc[~ranked, "rank_status"].str.startswith("NOT_RANKED").all()  # never silently unranked
    assert epoch1_result.run_record["catalog"]["flux_unit"] == "electron"


def test_run_is_deterministic(small_fits):
    a = analyze(small_fits)
    b = analyze(small_fits)
    pd.testing.assert_frame_equal(a.catalog, b.catalog)


def test_empty_image_gives_empty_catalogue(tmp_path):
    from astropy.io import fits

    p = tmp_path / "noise.fits"
    fits.PrimaryHDU(np.random.default_rng(0).normal(0, 1, (80, 80)).astype(np.float32)).writeto(p)
    r = analyze(p, AnalysisConfig(threshold_sigma=10))
    assert len(r.catalog) == 0 and len(r.candidates) == 0


def test_fully_masked_image_refused(tmp_path):
    from astropy.io import fits

    p = tmp_path / "nan.fits"
    fits.PrimaryHDU(np.full((40, 40), np.nan, np.float32)).writeto(p)
    with pytest.raises(InvalidDataError):
        analyze(p)


def test_outputs_written_and_input_untouched(tmp_path, small_fits):
    from astron.core.provenance import sha256_file

    before = sha256_file(small_fits)
    r = analyze(small_fits, output_dir=tmp_path / "out")
    for name in ("catalog.csv", "candidates.csv", "run_record.json", "overview.png", "report.html", "report.md", "report.pdf"):
        assert (tmp_path / "out" / name).exists(), name
    assert sha256_file(small_fits) == before
    html = (tmp_path / "out" / "report.html").read_text()
    assert "not a probability" in html and "SYNTHETIC" in html
    assert r.run_record["disclaimer"]


def test_refuses_to_write_next_to_raw_data(small_fits):
    with pytest.raises(InvalidDataError):
        analyze(small_fits, output_dir=small_fits.parent)


def test_light_curve_refused_by_image_pipeline(demo_dir):
    with pytest.raises(InvalidDataError):
        analyze(demo_dir / "synthetic_lightcurve.fits")
