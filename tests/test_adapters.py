"""Adapters: identification, metadata, immutability, provenance, refusals."""

from __future__ import annotations

import json

import numpy as np
import pytest
from astropy.io import fits

from achird.adapters.base import detect_adapter, list_adapters, open_dataset
from achird.core.errors import IntegrityError, UnsupportedProductError
from achird.core.provenance import sha256_file
from achird.core.vocabulary import DataKind
from achird.models.observation import Observation
from achird.models.spectrum import SpectralCube, Spectrum1D
from achird.models.timeseries import LightCurve


def test_registry_lists_all_observatories():
    names = {a.name for a in list_adapters()}
    assert {"roman", "jwst", "hubble", "euclid", "rubin", "tess", "eso", "alma", "generic_fits", "synthetic"} <= names
    for a in list_adapters():
        d = a.describe()
        assert d["status"] and d["supported_products"]


def test_synthetic_demo_files(demo_dir):
    kinds = {"synthetic_field_epoch1.fits": Observation, "synthetic_lightcurve.fits": LightCurve,
             "synthetic_spectrum.fits": Spectrum1D, "synthetic_cube.fits": SpectralCube}
    for name, cls in kinds.items():
        ds = open_dataset(demo_dir / name)
        assert isinstance(ds, cls)
        assert ds.data_kind == DataKind.SYNTHETIC
        assert detect_adapter(demo_dir / name)[0].name == "synthetic"


def test_observation_is_read_only_and_file_unchanged(small_fits):
    before = sha256_file(small_fits)
    obs = open_dataset(small_fits)
    with pytest.raises(ValueError):
        obs.science[0, 0] = 1.0
    assert sha256_file(small_fits) == before
    assert obs.provenance.sha256 == before[0]


def test_jwst_cal(jwst_cal):
    obs = open_dataset(jwst_cal)
    assert detect_adapter(jwst_cal)[0].name == "jwst"
    assert "Webb" in obs.observatory and obs.instrument == "NIRCAM" and obs.filter_name == "F200W"
    assert obs.unit == "MJy/sr"
    assert obs.dq is not None and obs.dq_dictionary is not None
    assert obs.pixel_scale_or_none() == pytest.approx(0.031, rel=1e-3)
    assert obs.psf_fwhm_arcsec.known
    # A reader accepting a file does not make it an observation.
    assert obs.data_kind == DataKind.UNVERIFIED


@pytest.mark.parametrize("suffix", ["uncal", "rate", "rateints"])
def test_jwst_rejects_uncalibrated(tmp_path, jwst_cal, suffix):
    bad = tmp_path / jwst_cal.name.replace("_cal", f"_{suffix}")
    bad.write_bytes(jwst_cal.read_bytes())
    with pytest.raises(UnsupportedProductError):
        open_dataset(bad)


def test_jwst_rejects_unphotometered(tmp_path, jwst_cal):
    with fits.open(jwst_cal) as h:
        h[0].header["S_PHOTOM"] = "SKIPPED"
        out = tmp_path / "x_cal.fits"
        h.writeto(out)
    with pytest.raises(UnsupportedProductError):
        open_dataset(out)


def test_hubble_flt_chips_and_drz(hst_flt, hst_drz):
    o1 = open_dataset(hst_flt)
    o2 = open_dataset(hst_flt, chip=2)
    assert o1.observatory.upper().startswith("H") and o1.instrument == "WFC3"
    assert o1.filter_name == "F606W" and o2.metadata.get("chip", 2) == 2
    d = open_dataset(hst_drz)
    assert d.filter_name == "F814W"
    assert d.uncertainty is None  # WHT is a weight map, never silently used as an uncertainty
    assert "WHT" in d.extra_planes or "wht" in {k.lower() for k in d.extra_planes}


def test_rubin_mask_dictionary(rubin_calexp):
    obs = open_dataset(rubin_calexp)
    assert detect_adapter(rubin_calexp)[0].name == "rubin"
    assert obs.uncertainty_type == "VARIANCE"
    assert obs.dq_dictionary is not None
    assert obs.dq_dictionary.by_name("SAT").value == 2


def test_euclid_mer_with_rms_companion(euclid_mer):
    obs = open_dataset(euclid_mer)
    assert detect_adapter(euclid_mer)[0].name == "euclid"
    assert obs.uncertainty is not None
    assert obs.data_kind == DataKind.UNVERIFIED


def test_tess_lightcurve_quality(tess_lc):
    lc = open_dataset(tess_lc)
    assert isinstance(lc, LightCurve)
    assert lc.flux_column == "PDCSAP_FLUX"
    good = lc.good_mask()
    assert not good[100:120].any() and good[:100].all()
    sap = open_dataset(tess_lc, flux_column="SAP_FLUX")
    assert sap.flux_column == "SAP_FLUX"


def test_eso_sdp_spectrum(eso_spectrum):
    sp = open_dataset(eso_spectrum)
    assert isinstance(sp, Spectrum1D)
    assert sp.spectral_unit == "nm"
    assert sp.flux_err is not None


def test_alma_continuum_beam(alma_continuum):
    obs = open_dataset(alma_continuum)
    assert isinstance(obs, Observation)
    assert obs.beam is not None and obs.beam.major_arcsec == pytest.approx(0.5)
    assert obs.unit == "Jy/beam"


def test_generic_fits_fallback(tmp_path):
    p = tmp_path / "plain.fits"
    fits.PrimaryHDU(np.random.default_rng(0).normal(size=(40, 40)).astype(np.float32)).writeto(p)
    obs = open_dataset(p)
    assert detect_adapter(p)[0].name == "generic_fits"
    assert obs.dq is None and obs.data_kind == DataKind.UNVERIFIED


def test_acquisition_sidecar_promotes_only_with_matching_checksum(tmp_path, jwst_cal):
    sha, size = sha256_file(jwst_cal)
    side = jwst_cal.with_name(jwst_cal.name + ".achird.json")
    side.write_text(json.dumps({"sha256": sha, "nbytes": size, "archive": "MAST", "archive_id": "fixture"}))
    assert open_dataset(jwst_cal).data_kind == DataKind.OBSERVATION
    side.write_text(json.dumps({"sha256": "0" * 64, "archive": "MAST"}))
    assert open_dataset(jwst_cal).data_kind == DataKind.UNVERIFIED
    side.unlink()
    old = jwst_cal.with_name(jwst_cal.name + ".astron.json")  # its name before the software was renamed
    old.write_text(json.dumps({"sha256": sha, "nbytes": size, "archive": "MAST", "archive_id": "fixture"}))
    assert open_dataset(jwst_cal).data_kind == DataKind.OBSERVATION


def test_synthetic_file_stays_synthetic_even_with_sidecar(tmp_path, small_fits):
    copy = tmp_path / small_fits.name
    copy.write_bytes(small_fits.read_bytes())
    sha, size = sha256_file(copy)
    copy.with_name(copy.name + ".achird.json").write_text(json.dumps({"sha256": sha, "archive": "MAST"}))
    assert open_dataset(copy).data_kind == DataKind.SYNTHETIC


def test_integrity_error_if_file_changes(monkeypatch, small_fits):
    from achird.core import provenance

    real = provenance.sha256_file
    calls = {"n": 0}

    def fake(path):
        calls["n"] += 1
        sha, size = real(path)
        return (sha if calls["n"] == 1 else "f" * 64), size

    monkeypatch.setattr(provenance, "sha256_file", fake)
    monkeypatch.setattr("achird.adapters.fits_common.sha256_file", fake)
    with pytest.raises(IntegrityError):
        open_dataset(small_fits)


def test_legacy_npz_layouts(tmp_path):
    rng = np.random.default_rng(1)
    np.savez(tmp_path / "ngrst.npz", data=rng.normal(size=(64, 64)))
    np.savez(tmp_path / "recover.npz", image=rng.normal(size=(64, 64)))
    for name in ("ngrst.npz", "recover.npz"):
        obs = open_dataset(tmp_path / name)
        assert obs.shape == (64, 64)
        assert obs.data_kind == DataKind.SYNTHETIC


@pytest.mark.roman
@pytest.mark.parametrize("kind", ["ImageModel", "MosaicModel"])
def test_roman_fake_models(tmp_path, kind):
    pytest.importorskip("roman_datamodels")
    from roman_datamodels import datamodels as dm

    model = getattr(dm, kind).create_fake_data(shape=(64, 64))
    name = "r0000101001001001001_0001_wfi01_f158_cal.asdf" if kind == "ImageModel" else "r00001_f158_coadd.asdf"
    path = tmp_path / name
    model.save(path)
    obs = open_dataset(path)
    assert detect_adapter(path)[0].name == "roman"
    assert obs.product_level == ("L2" if kind == "ImageModel" else "L3")
    assert obs.data_kind in (DataKind.UNVERIFIED, DataKind.SIMULATION)
    assert obs.science.dtype == np.float32
    with pytest.raises(ValueError):
        obs.science[0, 0] = 0


@pytest.mark.roman
def test_roman_rejects_ramp(tmp_path):
    pytest.importorskip("roman_datamodels")
    from roman_datamodels import datamodels as dm

    path = tmp_path / "r0000101001001001001_0001_wfi01_uncal.asdf"
    dm.RampModel.create_fake_data(shape=(4, 32, 32)).save(path)
    with pytest.raises(UnsupportedProductError):
        open_dataset(path, adapter="roman")


def test_corrupt_asdf_rejected(tmp_path):
    path = tmp_path / "broken_cal.asdf"
    path.write_bytes(b"#ASDF 1.0.0\nnot really asdf")
    with pytest.raises(Exception):  # noqa: B017 - any clear refusal is acceptable
        open_dataset(path)
