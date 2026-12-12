"""The documented example adapter must keep working (docs/adding_an_observatory.md)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
from astropy.io import fits

import astron
from astron.core.vocabulary import DataKind

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "adapters" / "example_survey_adapter.py"


def test_example_adapter(tmp_path):
    spec = importlib.util.spec_from_file_location("example_survey_adapter", EXAMPLE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    rng = np.random.default_rng(1)
    primary = fits.PrimaryHDU()
    primary.header.update(TELESCOP="EST", INSTRUME="ESTCAM", FILTER="r", OBS_ID="est-1")
    img = fits.ImageHDU(rng.normal(10, 1, (64, 64)).astype("f4"), name="IMAGE")
    img.header["BUNIT"] = "electron/s"
    noise = fits.ImageHDU(np.ones((64, 64), "f4"), name="NOISE")
    flags = fits.ImageHDU(np.zeros((64, 64), "i4"), name="FLAGS")
    path = tmp_path / "est_image.fits"
    fits.HDUList([primary, img, noise, flags]).writeto(path)

    obs = astron.open_dataset(path)
    assert obs.provenance.adapter == "example_survey"
    assert obs.observatory == "Example Survey Telescope" and obs.filter_name == "r"
    assert obs.data_kind == DataKind.UNVERIFIED          # no acquisition sidecar
    assert obs.uncertainty is not None and obs.dq is not None
