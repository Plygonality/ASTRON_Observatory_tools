"""Synthetic test data with saved truth. NOT telescope observations.

Every file written here carries ``ASTRKIND = 'SYNTHETIC'`` in its primary
header and a ``TELESCOP`` value beginning with ``SYNTHETIC``. The synthetic
adapter reads them as :attr:`DataKind.SYNTHETIC`, and every report built from
them says so. They exist to test the software and to give a first-run demo
that needs no archive access.

Contents of the default imaging scene (``make_image_scene``):

* ~300 Gaussian-PSF stars and ~40 exponential-disc galaxies;
* planted unusual objects: a highly elongated arc-like source, a large diffuse
  low-surface-brightness blob, a very compact bright source;
* detector artefacts with DQ flags: a cosmic-ray-like sharp hit (flagged
  ``COSMIC_RAY``), a hot pixel (``HOT``), a saturated star (``SATURATED``),
  and a bad column (``DO_NOT_USE``);
* a TAN WCS centred on an arbitrary, empty-looking position.

``make_epoch_pair`` writes a second epoch with a new point source and a
variable star; ``make_multiband_pair`` writes a lower-resolution "infrared"
view containing an infrared-only source. Light curves, spectra and cubes have
their own generators.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from achird.core.dq import DETECTOR_REFERENCE, EXCLUSION, EXPOSURE_CONDITION, DQDictionary, DQFlag

SYNTHETIC_TELESCOPE = "SYNTHETIC-ACHIRD"
DEFAULT_RA = 150.1163  # arbitrary demonstration pointing
DEFAULT_DEC = 2.2058
GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))


def synthetic_dq_dictionary() -> DQDictionary:
    return DQDictionary(
        name="ACHIRD_SYNTHETIC_DQ",
        source="achird.synthetic (declared by the generator)",
        flags=(
            DQFlag("DO_NOT_USE", 1, EXCLUSION, "Pixel should not be used."),
            DQFlag("SATURATED", 2, EXPOSURE_CONDITION, "Saturated pixel."),
            DQFlag("COSMIC_RAY", 4, EXPOSURE_CONDITION, "Cosmic-ray hit."),
            DQFlag("HOT", 8, DETECTOR_REFERENCE, "Hot pixel."),
        ),
        default_exclude=frozenset({"DO_NOT_USE"}),
        note="Synthetic DQ convention used only by ACHIRD test data.",
    )


@dataclass
class SyntheticImage:
    science: np.ndarray
    err: np.ndarray
    dq: np.ndarray
    wcs: WCS
    truth: pd.DataFrame
    header: dict


def tan_wcs(shape: tuple[int, int], ra: float, dec: float, scale_arcsec: float) -> WCS:
    w = WCS(naxis=2)
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    w.wcs.crval = [ra, dec]
    w.wcs.crpix = [(shape[1] + 1) / 2.0, (shape[0] + 1) / 2.0]
    w.wcs.cdelt = [-scale_arcsec / 3600.0, scale_arcsec / 3600.0]
    w.wcs.cunit = ["deg", "deg"]
    return w


def add_gaussian(image: np.ndarray, x: float, y: float, flux: float, sigma_x: float,
                 sigma_y: float | None = None, theta: float = 0.0) -> float:
    """Add an elliptical Gaussian with *total* flux ``flux``. Returns flux added on-image."""
    sigma_y = sigma_x if sigma_y is None else sigma_y
    radius = int(np.ceil(6 * max(sigma_x, sigma_y)))
    x0, x1 = max(0, int(x) - radius), min(image.shape[1], int(x) + radius + 2)
    y0, y1 = max(0, int(y) - radius), min(image.shape[0], int(y) + radius + 2)
    if x0 >= x1 or y0 >= y1:
        return 0.0
    yy, xx = np.mgrid[y0:y1, x0:x1]
    dx, dy = xx - x, yy - y
    c, s = np.cos(theta), np.sin(theta)
    u, v = c * dx + s * dy, -s * dx + c * dy
    stamp = np.exp(-0.5 * ((u / sigma_x) ** 2 + (v / sigma_y) ** 2))
    stamp *= flux / (2 * np.pi * sigma_x * sigma_y)
    image[y0:y1, x0:x1] += stamp
    return float(stamp.sum())


def add_exponential(image: np.ndarray, x: float, y: float, flux: float, scale: float,
                    axis_ratio: float = 1.0, theta: float = 0.0) -> float:
    radius = int(np.ceil(10 * scale))
    x0, x1 = max(0, int(x) - radius), min(image.shape[1], int(x) + radius + 2)
    y0, y1 = max(0, int(y) - radius), min(image.shape[0], int(y) + radius + 2)
    yy, xx = np.mgrid[y0:y1, x0:x1]
    dx, dy = xx - x, yy - y
    c, s = np.cos(theta), np.sin(theta)
    u, v = c * dx + s * dy, (-s * dx + c * dy) / axis_ratio
    profile = np.exp(-np.hypot(u, v) / scale)
    norm = 2 * np.pi * scale**2 * axis_ratio
    stamp = profile * flux / norm
    image[y0:y1, x0:x1] += stamp
    return float(stamp.sum())


def make_image_scene(
    size: int = 512,
    seed: int = 2026,
    fwhm_px: float = 2.5,
    scale_arcsec: float = 0.1,
    background: float = 100.0,
    read_noise: float = 5.0,
    gain: float = 1.0,
    ra: float = DEFAULT_RA,
    dec: float = DEFAULT_DEC,
    n_stars: int = 300,
    n_galaxies: int = 40,
    plant_anomalies: bool = True,
    plant_artifacts: bool = True,
    extra_sources: list[dict] | None = None,
    exclude_ids: set[str] | None = None,
    noise_seed: int | None = None,
) -> SyntheticImage:
    """Draw a scene in electrons with Poisson + read noise and a matching ERR plane."""
    rng = np.random.default_rng(seed)
    model = np.zeros((size, size), dtype=np.float64)
    sigma = fwhm_px / GAUSS_FWHM
    rows: list[dict] = []
    margin = 12
    exclude_ids = exclude_ids or set()

    def place() -> tuple[float, float]:
        return float(rng.uniform(margin, size - margin)), float(rng.uniform(margin, size - margin))

    for i in range(n_stars):
        x, y = place()
        flux = float(10 ** rng.uniform(2.6, 4.6))
        sid = f"star-{i:04d}"
        if sid not in exclude_ids:
            add_gaussian(model, x, y, flux, sigma)
            rows.append(dict(truth_id=sid, x=x, y=y, flux=flux, kind="star", fwhm_px=fwhm_px))
    for i in range(n_galaxies):
        x, y = place()
        flux = float(10 ** rng.uniform(3.2, 4.6))
        scale = float(rng.uniform(1.5, 4.0))
        q = float(rng.uniform(0.35, 1.0))
        th = float(rng.uniform(0, np.pi))
        add_exponential(model, x, y, flux, scale, q, th)
        rows.append(dict(truth_id=f"galaxy-{i:03d}", x=x, y=y, flux=flux, kind="galaxy",
                         fwhm_px=np.nan, scale_px=scale, axis_ratio=q))

    if plant_anomalies:
        c = size / 512.0
        planted = [
            ("anomaly-arc", 0.30 * size, 0.70 * size, 4.0e4, dict(sigma_x=14 * c, sigma_y=1.3, theta=0.6), "elongated_arc"),
            ("anomaly-diffuse", 0.72 * size, 0.30 * size, 6.0e4, dict(sigma_x=18 * c, sigma_y=15 * c, theta=0.0), "diffuse_lsb"),
            ("anomaly-compact", 0.62 * size, 0.78 * size, 3.0e5, dict(sigma_x=sigma, sigma_y=sigma, theta=0.0), "compact_bright"),
        ]
        for sid, x, y, flux, shape, kind in planted:
            add_gaussian(model, x, y, flux, shape["sigma_x"], shape["sigma_y"], shape["theta"])
            rows.append(dict(truth_id=sid, x=x, y=y, flux=flux, kind=kind, fwhm_px=np.nan))

    for src in extra_sources or []:
        add_gaussian(model, src["x"], src["y"], src["flux"], sigma)
        rows.append(dict(truth_id=src["truth_id"], x=src["x"], y=src["y"], flux=src["flux"],
                         kind=src.get("kind", "star"), fwhm_px=fwhm_px))

    expected = background + model
    nrng = np.random.default_rng(seed + 1 if noise_seed is None else noise_seed)
    science = nrng.poisson(np.clip(expected * gain, 0, None)).astype(np.float64) / gain
    science += nrng.normal(0.0, read_noise, size=model.shape)
    err = np.sqrt(np.clip(expected, 0, None) / gain + read_noise**2)
    dq = np.zeros(model.shape, dtype=np.uint32)

    if plant_artifacts:
        # Cosmic-ray-like hit: two adjacent pixels, far sharper than the PSF.
        cx, cy = int(0.15 * size), int(0.20 * size)
        science[cy, cx] += 4000.0
        science[cy, cx + 1] += 1500.0
        dq[cy, cx] |= 4
        dq[cy, cx + 1] |= 4
        rows.append(dict(truth_id="artifact-cosmic-ray", x=float(cx), y=float(cy), flux=5500.0, kind="cosmic_ray"))
        # Hot pixel (reference condition) without a source.
        hx, hy = int(0.85 * size), int(0.85 * size)
        science[hy, hx] += 2500.0
        dq[hy, hx] |= 8
        rows.append(dict(truth_id="artifact-hot-pixel", x=float(hx), y=float(hy), flux=2500.0, kind="hot_pixel"))
        # Saturated star: clip at a full-well level and flag.
        sx, sy = 0.45 * size, 0.15 * size
        add_gaussian(science, sx, sy, 4.0e5, sigma)
        full_well = 30000.0
        sat = science > full_well
        science[sat] = full_well
        dq[sat] |= 2
        rows.append(dict(truth_id="artifact-saturated-star", x=sx, y=sy, flux=4.0e5, kind="saturated_star"))
        # Bad column flagged DO_NOT_USE with garbage values.
        col = int(0.55 * size)
        science[:, col] = nrng.normal(0, 500.0, size=size)
        dq[:, col] |= 1

    wcs = tan_wcs((size, size), ra, dec, scale_arcsec)
    truth = pd.DataFrame(rows)
    ra_t, dec_t = wcs.pixel_to_world_values(truth["x"].to_numpy(), truth["y"].to_numpy())
    truth["ra"], truth["dec"] = ra_t, dec_t
    header = {
        "BUNIT": "electron",
        "PSF_FWHM": (fwhm_px * scale_arcsec, "[arcsec] generator PSF FWHM (Gaussian)"),
        "BKG": (background, "[electron] generator background level"),
        "RDNOISE": (read_noise, "[electron] generator read noise"),
        "GAIN": (gain, "[electron/electron] generator gain"),
        "SEED": (seed, "generator seed"),
    }
    return SyntheticImage(science, err, dq, wcs, truth, header)


def write_image_fits(scene: SyntheticImage, path: str | Path, *, band: str = "SYN-V",
                     date_obs: str = "2026-06-01T00:00:00", exptime: float = 1000.0,
                     instrument: str = "SYNTH-IMAGER", obs_id: str = "synthetic-0001") -> Path:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    primary = fits.PrimaryHDU()
    ph = primary.header
    ph["ASTRKIND"] = ("SYNTHETIC", "ACHIRD synthetic test data, NOT an observation")
    ph["TELESCOP"] = SYNTHETIC_TELESCOPE
    ph["INSTRUME"] = instrument
    ph["FILTER"] = band
    ph["DATE-OBS"] = date_obs
    ph["EXPTIME"] = exptime
    ph["OBS_ID"] = obs_id
    ph["COMMENT"] = "Synthetic image generated by achird.synthetic. Not a telescope observation."
    wcs_header = scene.wcs.to_header()
    sci = fits.ImageHDU(scene.science.astype(np.float32), header=wcs_header, name="SCI")
    for key, value in scene.header.items():
        sci.header[key] = value
    err = fits.ImageHDU(scene.err.astype(np.float32), header=wcs_header, name="ERR")
    err.header["BUNIT"] = "electron"
    dq = fits.ImageHDU(scene.dq, name="DQ")
    truth = fits.BinTableHDU(Table.from_pandas(scene.truth), name="TRUTH")
    fits.HDUList([primary, sci, err, dq, truth]).writeto(target, overwrite=True)
    scene.truth.to_csv(target.with_name(target.stem + "_truth.csv"), index=False)
    return target


def make_demo_dataset(directory: str | Path, seed: int = 2026) -> dict[str, Path]:
    """Write the complete offline demonstration set used by ``achird demo``."""
    out = Path(directory)
    out.mkdir(parents=True, exist_ok=True)
    paths: dict[str, Path] = {}

    epoch1 = make_image_scene(seed=seed)
    paths["image_epoch1"] = write_image_fits(epoch1, out / "synthetic_field_epoch1.fits",
                                             date_obs="2026-06-01T00:00:00", obs_id="synthetic-e1")
    # Second epoch: same stars (same seed), a new transient point source, a brightened star.
    transient = dict(truth_id="transient-new", x=0.40 * 512, y=0.40 * 512, flux=2.0e4, kind="transient")
    epoch2 = make_image_scene(seed=seed, extra_sources=[transient], noise_seed=seed + 99)
    _brighten_star(epoch2, "star-0010", factor=3.0, fwhm_px=2.5)
    paths["image_epoch2"] = write_image_fits(epoch2, out / "synthetic_field_epoch2.fits",
                                             date_obs="2026-07-01T00:00:00", obs_id="synthetic-e2")
    # Infrared-like view: coarser pixels, broader PSF, plus an IR-only source.
    paths["image_ir"] = write_multiband_view(out / "synthetic_field_ir.fits", seed=seed)
    paths["lightcurve"] = write_lightcurve(out / "synthetic_lightcurve.fits", seed=seed)
    paths["spectrum"] = write_spectrum(out / "synthetic_spectrum.fits", seed=seed)
    paths["cube"] = write_cube(out / "synthetic_cube.fits", seed=seed)
    (out / "README.txt").write_text(
        "Every file in this folder is SYNTHETIC test data generated by achird.synthetic.\n"
        "None of it is a telescope observation. Truth tables are stored beside the images\n"
        "(*_truth.csv) and in the TRUTH FITS extension.\n",
        encoding="utf-8",
    )
    return paths


def _brighten_star(scene: SyntheticImage, truth_id: str, factor: float, fwhm_px: float) -> None:
    row = scene.truth.loc[scene.truth["truth_id"] == truth_id].iloc[0]
    extra = float(row["flux"]) * (factor - 1.0)
    add_gaussian(scene.science, float(row["x"]), float(row["y"]), extra, fwhm_px / GAUSS_FWHM)
    scene.truth.loc[scene.truth["truth_id"] == truth_id, "kind"] = "variable_star"
    scene.truth.loc[scene.truth["truth_id"] == truth_id, "flux"] = float(row["flux"]) * factor


def write_multiband_view(path: str | Path, seed: int = 2026) -> Path:
    """Same sky at 0.2"/px with a 3.5 px FWHM; includes an IR-only source."""
    base = make_image_scene(seed=seed, plant_artifacts=False)
    size = 256
    scale = 0.2
    fwhm = 3.5
    rng = np.random.default_rng(seed + 7)
    model = np.zeros((size, size))
    hi_wcs = base.wcs
    lo_wcs = tan_wcs((size, size), DEFAULT_RA, DEFAULT_DEC, scale)
    rows = []
    for _, row in base.truth.iterrows():
        x, y = lo_wcs.world_to_pixel_values(row["ra"], row["dec"])
        colour = 0.6 if row["kind"] == "star" else 1.8 if row["kind"] == "galaxy" else 1.0
        flux = float(row["flux"]) * colour
        add_gaussian(model, float(x), float(y), flux, fwhm / GAUSS_FWHM)
        rows.append(dict(truth_id=row["truth_id"], x=float(x), y=float(y), flux=flux, kind=row["kind"]))
    ir_only = dict(truth_id="ir-only-source", x=0.25 * size, y=0.35 * size, flux=3.0e4, kind="ir_only")
    add_gaussian(model, ir_only["x"], ir_only["y"], ir_only["flux"], fwhm / GAUSS_FWHM)
    rows.append(ir_only)
    bkg = 300.0
    science = rng.poisson(model + bkg).astype(float) + rng.normal(0, 8.0, model.shape)
    err = np.sqrt(model + bkg + 64.0)
    truth = pd.DataFrame(rows)
    ra_t, dec_t = lo_wcs.pixel_to_world_values(truth["x"].to_numpy(), truth["y"].to_numpy())
    truth["ra"], truth["dec"] = ra_t, dec_t
    del hi_wcs
    scene = SyntheticImage(science, err, np.zeros((size, size), np.uint32), lo_wcs, truth,
                           {"BUNIT": "electron", "PSF_FWHM": (fwhm * scale, "[arcsec] generator PSF FWHM")})
    return write_image_fits(scene, path, band="SYN-K", instrument="SYNTH-IR-CAMERA",
                            date_obs="2025-11-15T00:00:00", obs_id="synthetic-ir")


def write_lightcurve(path: str | Path, seed: int = 2026) -> Path:
    """TESS-like light curve: 27 d, 2-min cadence, transit (P=3.2 d) + one flare + quality flags."""
    rng = np.random.default_rng(seed)
    t = np.arange(0.0, 27.0, 2.0 / 60 / 24) + 3000.0
    flux = np.ones_like(t)
    period, t0, depth, dur = 3.2, 3001.3, 0.004, 0.12
    phase = ((t - t0 + 0.5 * period) % period) - 0.5 * period
    flux[np.abs(phase) < dur / 2] -= depth
    flux += 0.0015 * np.sin(2 * np.pi * t / 6.7)  # starspot modulation
    flare_t = 3015.4
    after = t >= flare_t
    flux[after] += 0.02 * np.exp(-(t[after] - flare_t) / 0.02)
    err = np.full_like(t, 0.0008)
    flux = flux + rng.normal(0, 0.0008, t.size)
    quality = np.zeros(t.size, dtype=np.int32)
    quality[(t > 3013.0) & (t < 3013.6)] = 32  # momentum dump
    flux[(t > 3013.0) & (t < 3013.6)] += 0.01  # corrupted cadences the default mask removes
    table = Table({"TIME": t, "PDCSAP_FLUX": flux * 1.0e4, "PDCSAP_FLUX_ERR": err * 1.0e4,
                   "SAP_FLUX": flux * 1.02e4, "SAP_FLUX_ERR": err * 1.02e4, "QUALITY": quality})
    hdu = fits.BinTableHDU(table, name="LIGHTCURVE")
    hdu.header["TUNIT2"] = "e-/s"
    hdu.header["TIMEUNIT"] = "d"
    hdu.header["TIMESYS"] = "TDB"
    hdu.header["BJDREFI"] = 2457000
    primary = fits.PrimaryHDU()
    ph = primary.header
    ph["ASTRKIND"] = "SYNTHETIC"
    ph["TELESCOP"] = SYNTHETIC_TELESCOPE + "-TIMESERIES"
    ph["OBJECT"] = "SYNTHETIC-LC-1"
    ph["RA_OBJ"] = DEFAULT_RA
    ph["DEC_OBJ"] = DEFAULT_DEC
    ph["COMMENT"] = "Synthetic light curve: transit P=3.2 d depth 0.4%, flare at 3015.4, rotation 6.7 d."
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([primary, hdu]).writeto(target, overwrite=True)
    return target


def write_spectrum(path: str | Path, seed: int = 2026) -> Path:
    """Optical spectrum: sloped continuum, H-alpha emission, Na D absorption, noise."""
    rng = np.random.default_rng(seed)
    wave = np.linspace(4000.0, 7000.0, 3000)
    cont = 1.0 + 0.2 * (wave - 5500) / 1500
    flux = cont.copy()
    flux += 0.8 * np.exp(-0.5 * ((wave - 6563.0) / 3.0) ** 2)
    flux -= 0.3 * np.exp(-0.5 * ((wave - 5892.0) / 2.5) ** 2)
    err = np.full_like(wave, 0.03)
    flux += rng.normal(0, 0.03, wave.size)
    col = fits.ColDefs([
        fits.Column(name="WAVE", format=f"{wave.size}D", unit="Angstrom", array=[wave]),
        fits.Column(name="FLUX", format=f"{wave.size}D", unit="1e-17 erg/s/cm2/Angstrom", array=[flux]),
        fits.Column(name="ERR", format=f"{wave.size}D", unit="1e-17 erg/s/cm2/Angstrom", array=[err]),
    ])
    hdu = fits.BinTableHDU.from_columns(col, name="SPECTRUM")
    primary = fits.PrimaryHDU()
    primary.header["ASTRKIND"] = "SYNTHETIC"
    primary.header["TELESCOP"] = SYNTHETIC_TELESCOPE + "-SPECTROGRAPH"
    primary.header["PRODCATG"] = "SCIENCE.SPECTRUM"
    primary.header["OBJECT"] = "SYNTHETIC-SPEC-1"
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fits.HDUList([primary, hdu]).writeto(target, overwrite=True)
    return target


def write_cube(path: str | Path, seed: int = 2026) -> Path:
    """Radio-like cube (Jy/beam): continuum source + a rotating line-emitting disc."""
    rng = np.random.default_rng(seed)
    nchan, ny, nx = 40, 64, 64
    freq = 230.538e9 + (np.arange(nchan) - nchan / 2) * 0.5e6
    yy, xx = np.mgrid[0:ny, 0:nx]
    cube = rng.normal(0, 0.002, (nchan, ny, nx))
    beam_sigma = 2.5
    cube += 0.01 * np.exp(-0.5 * (((xx - 32) / beam_sigma) ** 2 + ((yy - 32) / beam_sigma) ** 2))
    vel_offset = (xx - 32) * 0.4  # channels
    for k in range(nchan):
        centre = nchan / 2 + vel_offset
        cube[k] += 0.05 * np.exp(-0.5 * ((k - centre) / 1.5) ** 2) * np.exp(
            -0.5 * (((xx - 32) / 8.0) ** 2 + ((yy - 32) / 4.0) ** 2))
    header = fits.Header()
    header["CTYPE1"], header["CRVAL1"], header["CDELT1"], header["CRPIX1"], header["CUNIT1"] = "RA---SIN", DEFAULT_RA, -0.1 / 3600, 32.5, "deg"
    header["CTYPE2"], header["CRVAL2"], header["CDELT2"], header["CRPIX2"], header["CUNIT2"] = "DEC--SIN", DEFAULT_DEC, 0.1 / 3600, 32.5, "deg"
    header["CTYPE3"], header["CRVAL3"], header["CDELT3"], header["CRPIX3"], header["CUNIT3"] = "FREQ", freq[0], 0.5e6, 1.0, "Hz"
    header["BUNIT"] = "Jy/beam"
    pix = 0.1
    fwhm_arcsec = beam_sigma * GAUSS_FWHM * pix
    header["BMAJ"] = fwhm_arcsec / 3600
    header["BMIN"] = fwhm_arcsec / 3600
    header["BPA"] = 0.0
    header["RESTFRQ"] = 230.538e9
    header["ASTRKIND"] = "SYNTHETIC"
    header["TELESCOP"] = SYNTHETIC_TELESCOPE + "-INTERFEROMETER"
    header["OBJECT"] = "SYNTHETIC-CUBE-1"
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fits.PrimaryHDU(cube.astype(np.float32), header=header).writeto(target, overwrite=True)
    return target
