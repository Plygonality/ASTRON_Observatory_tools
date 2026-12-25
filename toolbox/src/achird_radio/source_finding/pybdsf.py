"""PyBDSF (Mohan & Rafferty 2015), the source finder behind LoTSS, returning the standard catalogue."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from astropy import units as u
from astropy.table import Table

from achird_radio.core.contracts import SOURCE_SCHEMA
from achird_radio.core.errors import ExternalToolError, InvalidDataError, need
from achird_radio.core.image import read_image
from achird_radio.source_finding.catalog import QualityFlag


@dataclass(frozen=True)
class PyBDSFConfig:
    """``rms_box`` and ``rms_box_bright`` are (box, step) in pixels; by default PyBDSF chooses them."""

    thresh_pix: float = 5.0
    thresh_isl: float = 4.0
    rms_box: tuple[int, int] | None = None
    rms_box_bright: tuple[int, int] | None = None
    adaptive_rms_box: bool = True
    adaptive_thresh: float = 150.0
    atrous: bool = False  # wavelet decomposition, for extended emission
    mean_map: str = "zero"
    ncores: int | None = None
    extra: dict[str, Any] = field(default_factory=dict)


LOTSS = PyBDSFConfig(5.0, 4.0, (150, 15), (60, 15), True, 150.0, True, "zero", None,
                     {"rms_map": True, "ini_method": "intensity", "flagging_opts": True, "flag_maxsize_fwhm": 0.5, "output_opts": True})


@dataclass
class PyBDSFResult:
    sources: Table
    gaussians: Table
    products: dict[str, Path]
    raw_sources: Table | None


_COLUMNS = {"source_id": "Source_id", "ra": "RA", "dec": "DEC", "e_ra": "E_RA", "e_dec": "E_DEC", "peak_flux": "Peak_flux", "e_peak_flux": "E_Peak_flux", "total_flux": "Total_flux",
            "e_total_flux": "E_Total_flux", "maj": "Maj", "min": "Min", "pa": "PA", "rms": "Isl_rms", "e_maj": "E_Maj", "e_min": "E_Min", "e_pa": "E_PA", "dc_maj": "DC_Maj",
            "dc_min": "DC_Min", "dc_pa": "DC_PA", "island_id": "Isl_id"}


def to_standard(raw: Table, freq_hz: float, beam, flux_name: str = "Source_id") -> Table:
    """Convert a PyBDSF catalogue. RA errors in PyBDSF are in degrees on the sky, so they are RA·cos(Dec) already."""
    t = Table()
    for std, src in {**_COLUMNS, "source_id": flux_name}.items():
        if src not in raw.colnames:
            raise InvalidDataError(f"The PyBDSF catalogue has no column {src}: {raw.colnames}")
        c = raw[src]
        if std == "source_id":
            t[std] = [f"{'src' if flux_name == 'Source_id' else 'gaus'}{int(v):05d}" for v in c]
        elif std == "island_id":
            t[std] = np.asarray(c, int)
        else:
            t[std] = np.asarray(c, float)
            t[std].unit = u.Unit(SOURCE_SCHEMA[std].unit if c.unit is None else str(c.unit).replace("beam-1", "beam-1"))
    t["freq"] = np.full(len(raw), freq_hz / 1e6)
    t["freq"].unit = u.MHz
    code = np.asarray(raw["S_Code"]).astype(str) if "S_Code" in raw.colnames else np.full(len(raw), "S")
    maj, mnr, emaj, emin = (np.asarray(raw[c], float) * 3600 for c in ("Maj", "Min", "E_Maj", "E_Min"))
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio, tol = maj * mnr / (beam.maj * beam.min), 3 * np.hypot(emaj / maj, emin / mnr)
        snr = np.asarray(raw["Peak_flux"], float) / np.asarray(raw["Isl_rms"], float)
    fl = np.where(ratio > 1 + tol, int(QualityFlag.RESOLVED), 0) | np.where(code != "S", int(QualityFlag.COMPLEX), 0)
    fl |= np.where(snr < 5, int(QualityFlag.LOW_SNR), 0) | np.where(ratio < 1 - tol, int(QualityFlag.SMALLER_THAN_BEAM), 0)
    t["flag"] = fl
    return SOURCE_SCHEMA.validate(t)


def run(image: str | Path, out_dir: str | Path, config: PyBDSFConfig | None = None, detection_image: str | Path | None = None) -> PyBDSFResult:
    """Run PyBDSF on an image and collect its catalogues and maps.

    Give the primary-beam corrected image as ``image`` and the uncorrected one as ``detection_image``: the noise is uniform in the latter, so thresholds
    keep their meaning, while the fluxes come from the former.
    """
    bdsf = need("bdsf", "finding", "source finding with PyBDSF")
    cfg = config or PyBDSFConfig()
    image, out = Path(image), Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    img = read_image(image)
    beam, freq = img.require_beam(), img.require_freq()
    kw: dict[str, Any] = dict(thresh="hard", thresh_pix=cfg.thresh_pix, thresh_isl=cfg.thresh_isl, adaptive_rms_box=cfg.adaptive_rms_box, adaptive_thresh=cfg.adaptive_thresh,
                              atrous_do=cfg.atrous, mean_map=cfg.mean_map, beam=(beam.maj / 3600, beam.min / 3600, beam.pa), frequency=freq, quiet=True,
                              rms_box=cfg.rms_box, rms_box_bright=cfg.rms_box_bright, ncores=cfg.ncores)
    if detection_image is not None:
        kw["detection_image"] = str(detection_image)
    kw.update({k: v for k, v in cfg.extra.items() if not k.endswith("_opts")})
    try:
        res = bdsf.process_image(str(image), **kw)
    except Exception as exc:  # noqa: BLE001 - PyBDSF raises RuntimeError and many others
        raise ExternalToolError(f"PyBDSF failed on {image}: {type(exc).__name__}: {exc}") from exc
    products: dict[str, Path] = {}
    for kind, name in (("rms", "rms"), ("gaus_model", "model"), ("gaus_resid", "residual")):
        p = out / f"{image.stem}.{name}.fits"
        res.export_image(outfile=str(p), img_type=kind, clobber=True)
        if p.exists():
            products[name] = p
    tables = {}
    for kind, idcol in (("srl", "Source_id"), ("gaul", "Gaus_id")):
        p = out / f"{image.stem}.pybdsf.{kind}.fits"
        p.unlink(missing_ok=True)
        if res.nsrc:
            res.write_catalog(outfile=str(p), catalog_type=kind, format="fits", clobber=True)
        if p.exists():
            products[kind] = p
            raw = Table.read(p)
            tables[kind] = (to_standard(raw, freq, beam, idcol), raw)
        else:
            tables[kind] = (_empty(), None)
    for t, _ in tables.values():
        t.meta.clear()
        t.meta.update(finder=f"PyBDSF {bdsf.__version__}", beam=(beam.maj, beam.min, beam.pa), synthetic=img.synthetic, image=str(image))
    return PyBDSFResult(tables["srl"][0], tables["gaul"][0], products, tables["srl"][1])


def _empty() -> Table:
    t = Table(names=[c.name for c in SOURCE_SCHEMA.columns], dtype=["U16"] + ["f8"] * 19 + ["i8"] * 3)
    for c in SOURCE_SCHEMA.columns:
        if c.unit:
            t[c.name].unit = u.Unit(c.unit)
    return SOURCE_SCHEMA.validate(t)
