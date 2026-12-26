"""Shared fixtures. Every file built here is a *layout fixture*: it has the
structure of a real archive product (extension names, header keywords, units)
filled with synthetic pixels. None of them is an observation, and the tests
check that ACHIRD never classifies them as one.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from astropy.io import fits

from achird.synthetic import make_demo_dataset, make_image_scene, tan_wcs, write_image_fits

RNG = np.random.default_rng(7)


@pytest.fixture(autouse=True)
def _isolated_database(tmp_path, monkeypatch):
    """No test writes to the user's candidate database, where nothing can be deleted."""
    monkeypatch.setenv("ACHIRD_DB", str(tmp_path / "shared.db"))


@pytest.fixture(scope="session")
def demo_dir(tmp_path_factory) -> Path:
    d = tmp_path_factory.mktemp("demo")
    make_demo_dataset(d)
    return d


@pytest.fixture(scope="session")
def small_scene():
    return make_image_scene(size=160, seed=11, n_stars=40, n_galaxies=6)


@pytest.fixture(scope="session")
def small_fits(tmp_path_factory, small_scene) -> Path:
    path = tmp_path_factory.mktemp("small") / "small_field.fits"
    write_image_fits(small_scene, path)
    return path


@pytest.fixture(scope="session")
def epoch1_result(demo_dir):
    from achird.pipeline import analyze

    return analyze(demo_dir / "synthetic_field_epoch1.fits")


def _image(scene=None, size=96):
    scene = scene or make_image_scene(size=size, seed=3, n_stars=15, n_galaxies=2, plant_anomalies=False)
    return scene


def _wcs_header(shape, scale=0.031):
    return tan_wcs(shape, 53.16, -27.78, scale).to_header()


@pytest.fixture
def jwst_cal(tmp_path) -> Path:
    s = _image()
    shape = s.science.shape
    ph = fits.Header({"TELESCOP": "JWST", "INSTRUME": "NIRCAM", "DETECTOR": "NRCB1", "FILTER": "F200W",
                      "PUPIL": "CLEAR", "S_PHOTOM": "COMPLETE", "DATE-OBS": "2023-01-01", "TIME-OBS": "00:00:00",
                      "EFFEXPTM": 1000.0, "OBS_ID": "V00000000000_LAYOUT_FIXTURE"})
    sh = _wcs_header(shape)
    sh.update({"EXTNAME": "SCI", "BUNIT": "MJy/sr", "PIXAR_A2": 0.031 ** 2})
    hdus = [fits.PrimaryHDU(header=ph), fits.ImageHDU(s.science.astype(np.float32) * 1e-3, sh),
            fits.ImageHDU(s.err.astype(np.float32) * 1e-3, fits.Header({"EXTNAME": "ERR", "BUNIT": "MJy/sr"})),
            fits.ImageHDU(s.dq.astype(np.uint32), fits.Header({"EXTNAME": "DQ"})),
            fits.ImageHDU((s.err.astype(np.float32) * 1e-3) ** 2, fits.Header({"EXTNAME": "VAR_POISSON"}))]
    path = tmp_path / "jw00000001001_01101_00001_nrcb1_cal.fits"
    fits.HDUList(hdus).writeto(path)
    return path


@pytest.fixture
def hst_flt(tmp_path) -> Path:
    s = _image()
    ph = fits.Header({"TELESCOP": "HST", "INSTRUME": "WFC3", "DETECTOR": "UVIS", "FILTER": "F606W",
                      "DATE-OBS": "2015-05-05", "EXPTIME": 600.0, "ROOTNAME": "layoutfx"})
    hdus = [fits.PrimaryHDU(header=ph)]
    for chip in (1, 2):
        sh = _wcs_header(s.science.shape, 0.04)
        sh.update({"EXTNAME": "SCI", "EXTVER": chip, "BUNIT": "ELECTRONS"})
        hdus += [fits.ImageHDU(s.science.astype(np.float32), sh),
                 fits.ImageHDU(s.err.astype(np.float32), fits.Header({"EXTNAME": "ERR", "EXTVER": chip})),
                 fits.ImageHDU(s.dq.astype(np.int16), fits.Header({"EXTNAME": "DQ", "EXTVER": chip}))]
    path = tmp_path / "layoutfx_flt.fits"
    fits.HDUList(hdus).writeto(path)
    return path


@pytest.fixture
def hst_drz(tmp_path) -> Path:
    s = _image()
    ph = fits.Header({"TELESCOP": "HST", "INSTRUME": "ACS", "DETECTOR": "WFC", "FILTER1": "F814W",
                      "FILTER2": "CLEAR2L", "EXPTIME": 1000.0})
    sh = _wcs_header(s.science.shape, 0.05)
    sh.update({"EXTNAME": "SCI", "BUNIT": "ELECTRONS/S"})
    hdus = [fits.PrimaryHDU(header=ph), fits.ImageHDU(s.science.astype(np.float32) / 1000, sh),
            fits.ImageHDU(np.full(s.science.shape, 1000.0, np.float32), fits.Header({"EXTNAME": "WHT"})),
            fits.ImageHDU(np.ones(s.science.shape, np.int32), fits.Header({"EXTNAME": "CTX"}))]
    path = tmp_path / "layoutfx_drz.fits"
    fits.HDUList(hdus).writeto(path)
    return path


@pytest.fixture
def rubin_calexp(tmp_path) -> Path:
    s = _image()
    ph = fits.Header({"TELESCOP": "LSST", "INSTRUME": "LSSTCam", "FILTER": "r", "EXPTIME": 30.0})
    ih = _wcs_header(s.science.shape, 0.2)
    ih.update({"EXTTYPE": "IMAGE", "EXTNAME": "IMAGE", "BUNIT": "nJy"})
    mh = fits.Header({"EXTTYPE": "MASK", "EXTNAME": "MASK", "MP_BAD": 0, "MP_SAT": 1, "MP_INTRP": 2,
                      "MP_CR": 3, "MP_EDGE": 4, "MP_DETECTED": 5, "MP_NO_DATA": 8})
    vh = fits.Header({"EXTTYPE": "VARIANCE", "EXTNAME": "VARIANCE"})
    mask = np.zeros(s.science.shape, np.int32)
    mask[s.dq == 1] |= 1
    hdus = [fits.PrimaryHDU(header=ph), fits.ImageHDU(s.science.astype(np.float32), ih),
            fits.ImageHDU(mask, mh), fits.ImageHDU((s.err ** 2).astype(np.float32), vh)]
    path = tmp_path / "calexp_layoutfx.fits"
    fits.HDUList(hdus).writeto(path)
    return path


@pytest.fixture
def euclid_mer(tmp_path) -> Path:
    s = _image()
    ph = _wcs_header(s.science.shape, 0.1)
    ph.update({"TELESCOP": "EUCLID", "INSTRUME": "VIS", "FILTER": "VIS", "BUNIT": "uJy"})
    path = tmp_path / "EUC_MER_BGSUB-MOSAIC-VIS_TILE000-LAYOUTFX.fits"
    fits.PrimaryHDU(s.science.astype(np.float32), ph).writeto(path)
    fits.PrimaryHDU(s.err.astype(np.float32), ph).writeto(tmp_path / "EUC_MER_MOSAIC-VIS-RMS_TILE000-LAYOUTFX.fits")
    return path


@pytest.fixture
def tess_lc(tmp_path) -> Path:
    n = 3000
    t = 2000.0 + np.arange(n) * (2 / 1440)
    flux = 1000 * (1 + 0.002 * np.sin(2 * np.pi * t / 1.3)) + RNG.normal(0, 0.5, n)
    q = np.zeros(n, np.int32)
    q[100:120] = 32  # DESAT (reaction-wheel desaturation)
    cols = [fits.Column("TIME", "D", "BJD - 2457000, days", array=t),
            fits.Column("SAP_FLUX", "E", "e-/s", array=flux),
            fits.Column("PDCSAP_FLUX", "E", "e-/s", array=flux),
            fits.Column("PDCSAP_FLUX_ERR", "E", "e-/s", array=np.full(n, 0.5)),
            fits.Column("QUALITY", "J", array=q)]
    th = fits.Header({"EXTNAME": "LIGHTCURVE", "BJDREFI": 2457000, "BJDREFF": 0.0, "TIMESYS": "TDB", "TIMEUNIT": "d"})
    ph = fits.Header({"TELESCOP": "TESS", "OBJECT": "TIC 0 (layout fixture)", "SECTOR": 1, "RA_OBJ": 10.0, "DEC_OBJ": -20.0})
    path = tmp_path / "tess2018206045859-s0001-0000000000000000-0120-s_lc.fits"
    fits.HDUList([fits.PrimaryHDU(header=ph), fits.BinTableHDU.from_columns(cols, th)]).writeto(path)
    return path


@pytest.fixture
def eso_spectrum(tmp_path) -> Path:
    wave = np.linspace(500.0, 700.0, 2000)  # nm
    flux = 1 + 2 * np.exp(-0.5 * ((wave - 656.28) / 0.15) ** 2) + RNG.normal(0, 0.02, wave.size)
    cols = [fits.Column("WAVE", f"{wave.size}D", "nm", array=[wave]),
            fits.Column("FLUX", f"{wave.size}D", "erg/s/cm2/Angstrom", array=[flux]),
            fits.Column("ERR", f"{wave.size}D", "erg/s/cm2/Angstrom", array=[np.full(wave.size, 0.02)])]
    ph = fits.Header({"ORIGIN": "ESO", "TELESCOP": "ESO-VLT-U2", "INSTRUME": "UVES", "PRODCATG": "SCIENCE.SPECTRUM",
                      "OBJECT": "layout fixture"})
    path = tmp_path / "ADP.2020-01-01T00_00_00.000.fits"
    fits.HDUList([fits.PrimaryHDU(header=ph), fits.BinTableHDU.from_columns(cols, fits.Header({"EXTNAME": "SPECTRUM"}))]).writeto(path)
    return path


@pytest.fixture
def alma_continuum(tmp_path) -> Path:
    ny = nx = 64
    yy, xx = np.mgrid[:ny, :nx]
    img = 1e-4 * RNG.normal(size=(ny, nx)) + 5e-3 * np.exp(-((xx - 32) ** 2 + (yy - 32) ** 2) / 8)
    h = fits.Header({"TELESCOP": "ALMA", "BUNIT": "Jy/beam", "BMAJ": 0.5 / 3600, "BMIN": 0.4 / 3600, "BPA": 30.0,
                     "CTYPE1": "RA---SIN", "CTYPE2": "DEC--SIN", "CTYPE3": "FREQ", "CTYPE4": "STOKES",
                     "CRVAL1": 83.8, "CRVAL2": -5.4, "CRVAL3": 2.3e11, "CRVAL4": 1.0,
                     "CDELT1": -0.1 / 3600, "CDELT2": 0.1 / 3600, "CDELT3": 2e9, "CDELT4": 1.0,
                     "CRPIX1": 32.0, "CRPIX2": 32.0, "CRPIX3": 1.0, "CRPIX4": 1.0,
                     "CUNIT1": "deg", "CUNIT2": "deg", "CUNIT3": "Hz", "RESTFRQ": 2.3e11, "OBJECT": "layout fixture"})
    path = tmp_path / "member.uid___A001_X0_X0.layoutfx_sci.spw0.cont.I.pbcor.fits"
    fits.PrimaryHDU(img[None, None].astype(np.float32), h).writeto(path)
    return path


@pytest.fixture
def candidates_frame() -> pd.DataFrame:
    return pd.DataFrame({"ra": [150.0, 150.01, 150.02], "dec": [2.0, 2.0, 2.0], "pos_err_arcsec": [0.05, 0.05, 0.05]})
