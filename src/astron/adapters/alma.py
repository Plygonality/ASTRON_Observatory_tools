"""ALMA (and generic radio/sub-mm interferometric FITS) adapter.

Interferometric images are not optical images:

* brightness is per synthesised beam (``BUNIT = Jy/beam``) and is never
  converted to per-pixel units implicitly;
* the resolution element is the beam (``BMAJ``, ``BMIN``, ``BPA``), not a PSF,
  and noise is correlated over roughly one beam area, so pixel-count detection
  thresholds are set in beams by the radio detection path;
* primary-beam-corrected images (``*.pbcor.*``) have noise that rises toward
  the field edge. The flag is taken from the filename (ALMA archive naming
  convention) and recorded as inferred from the filename.

A file with one spectral channel (after dropping degenerate Stokes/frequency
axes) becomes an :class:`Observation` (continuum image) with :attr:`beam` set.
A file with several channels becomes a :class:`SpectralCube` ordered
(spectral, y, x).
"""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any

import numpy as np
from astropy.wcs import WCS, FITSFixedWarning

from astron.adapters import fits_common as fc
from astron.adapters.base import ObservatoryAdapter, classify_kind, read_acquisition_record, register
from astron.adapters.generic_fits import build_image_observation
from astron.core.errors import UnsupportedProductError
from astron.core.provenance import ProvenanceRecord
from astron.core.vocabulary import ImplementationStatus
from astron.models.observation import Beam
from astron.models.spectrum import SpectralCube


def read_beam(header) -> Beam | None:
    bmaj, bmin, bpa = (fc.as_float(header.get(k)) for k in ("BMAJ", "BMIN", "BPA"))
    if bmaj is None or bmin is None:
        return None
    return Beam(bmaj * 3600.0, bmin * 3600.0, bpa or 0.0)


def _axes(header) -> tuple[WCS, list[str]]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        wcs = WCS(header)
    return wcs, [str(t).upper() for t in wcs.wcs.ctype]


def _squeeze(data: np.ndarray, header) -> tuple[np.ndarray, WCS, int | None]:
    """Drop degenerate (length-1) non-celestial axes. Returns data, wcs, spectral numpy axis."""
    wcs, ctypes = _axes(header)
    # numpy axis order is reverse of FITS axis order
    keep_fits_axes = []
    for i, ctype in enumerate(ctypes):
        n = data.shape[data.ndim - 1 - i]
        celestial = ctype.startswith(("RA", "DEC", "GLON", "GLAT"))
        if celestial or n > 1:
            keep_fits_axes.append(i)
    drop_np = tuple(data.ndim - 1 - i for i in range(len(ctypes)) if i not in keep_fits_axes)
    for axis in drop_np:
        if data.shape[axis] != 1:
            raise UnsupportedProductError("Cannot drop a non-degenerate axis.")
    squeezed = np.squeeze(data, axis=drop_np) if drop_np else data
    sub = wcs.sub([i + 1 for i in keep_fits_axes])
    spectral_np = None
    for j, i in enumerate(keep_fits_axes):
        if not ctypes[i].startswith(("RA", "DEC", "GLON", "GLAT")):
            spectral_np = len(keep_fits_axes) - 1 - j
    return squeezed, sub, spectral_np


def cube_from_hdu(path: Path, hdu, primary, sha: str, nbytes: int, adapter: ObservatoryAdapter,
                  observatory: str, err_hdu=None, synthetic: bool = False) -> SpectralCube:
    header = hdu.header.copy()
    for key in ("BMAJ", "BMIN", "BPA", "BUNIT", "RESTFRQ", "RESTFREQ"):
        if key not in header and primary is not None and key in primary:
            header[key] = primary[key]
    data, wcs, spectral_np = _squeeze(np.asarray(hdu.data), header)
    if data.ndim != 3 or spectral_np is None:
        raise UnsupportedProductError(f"{path.name}: expected a 3-D cube with one spectral axis, got {data.shape}.")
    data = np.moveaxis(data, spectral_np, 0)
    spec_wcs = wcs.spectral
    spectral_axis = spec_wcs.pixel_to_world_values(np.arange(data.shape[0]))
    spectral_axis = np.asarray(spectral_axis, dtype=float).ravel()
    ctype = str(spec_wcs.wcs.ctype[0]).upper()
    stype = "FREQUENCY" if ctype.startswith("FREQ") else "VELOCITY" if ctype.startswith(("VRAD", "VOPT", "VELO")) else "WAVELENGTH"
    cunit = str(spec_wcs.wcs.cunit[0]) or None
    celestial = wcs.celestial
    scale = fc.pixel_scale_from_wcs(celestial)
    acquisition = read_acquisition_record(path, sha)
    kind, note = classify_kind(acquisition, synthetic=synthetic, observatory=observatory)
    meta = {"header": fc.header_subset(header), "data_kind_note": note}
    if err_hdu is not None and err_hdu.data is not None:
        meta["error_cube_present"] = True
    return SpectralCube(
        data=np.array(data, dtype=np.float32, copy=True),
        spectral_axis=spectral_axis,
        observatory=observatory,
        data_kind=kind,
        provenance=ProvenanceRecord(str(path.resolve()), path.name, sha, nbytes, adapter.name, adapter.version,
                                    archive=(acquisition or {}).get("archive"),
                                    archive_id=(acquisition or {}).get("archive_id"), reader="astropy.io.fits",
                                    notes=[note]),
        spectral_unit=cunit,
        spectral_type=stype,
        brightness_unit=fc.clean(header.get("BUNIT")),
        celestial_wcs=celestial,
        beam=read_beam(header),
        rest_frequency_hz=fc.as_float(header.get("RESTFRQ") or header.get("RESTFREQ")),
        instrument=fc.clean(header.get("INSTRUME")),
        target=fc.clean(header.get("OBJECT")),
        pixel_scale_arcsec=scale.value,
        primary_beam_corrected=(".pbcor" in path.name.lower()) or None,
        metadata=meta,
    )


class ALMAAdapter(ObservatoryAdapter):
    name = "alma"
    observatory = "Atacama Large Millimeter/submillimeter Array"
    status = ImplementationStatus.PARTIALLY_IMPLEMENTED
    supported_products = "ALMA archive FITS images: continuum (2-D after squeezing) and spectral cubes."
    limitations = (
        "Visibilities (measurement sets) are not read; image products only.",
        "Primary-beam correction status is inferred from the '.pbcor' filename convention.",
        "Per-channel beams (CASA BEAMS table) are not read; the header beam is used.",
    )

    def identify(self, path: Path) -> float:
        header = fc.primary_header(path)
        if header is None:
            return 0.0
        return 0.95 if "ALMA" in str(header.get("TELESCOP", "")).upper() else 0.0

    def open(self, path: Path, **options: Any):
        return open_radio_fits(path, self, self.observatory)


def open_radio_fits(path: Path, adapter: ObservatoryAdapter, observatory: str, synthetic: bool = False):
    with fc.open_fits(path) as (hdul, sha, nbytes):
        hdu = fc.first_image_hdu(hdul, 4) or fc.first_image_hdu(hdul, 3) or fc.first_image_hdu(hdul, 2)
        if hdu is None:
            raise UnsupportedProductError(f"{path.name} has no image data.")
        primary = hdul[0].header
        data, wcs, spectral_np = _squeeze(np.asarray(hdu.data), hdu.header)
        if data.ndim == 3 and data.shape[spectral_np] > 1:
            return cube_from_hdu(path, hdu, primary, sha, nbytes, adapter, observatory, synthetic=synthetic)
        if data.ndim == 3:
            data = np.take(data, 0, axis=spectral_np)
        if data.ndim != 2:
            raise UnsupportedProductError(f"{path.name}: unsupported radio image shape {data.shape}.")

        class _H:  # minimal HDU-like wrapper for the shared builder
            pass

        two_d = _H()
        two_d.data = data
        two_d.header = wcs.celestial.to_header()
        for key in ("BUNIT", "BMAJ", "BMIN", "BPA", "DATE-OBS", "OBJECT"):
            if key in hdu.header:
                two_d.header[key] = hdu.header[key]
        obs = build_image_observation(
            path, sha256=sha, nbytes=nbytes, science_hdu=two_d, adapter=adapter, observatory=observatory,
            primary=primary, synthetic=synthetic, instrument=fc.first([primary], "INSTRUME"),
            filter_name=_band_label(hdu.header), product_level="image", product_type="CONTINUUM",
            beam=read_beam(hdu.header) or read_beam(primary),
            metadata={"primary_beam_corrected": (".pbcor" in path.name.lower()) or None,
                      "pbcor_source": "filename convention"},
        )
        return obs


def _band_label(header) -> str | None:
    for i in range(1, int(header.get("NAXIS", 0)) + 1):
        if str(header.get(f"CTYPE{i}", "")).upper().startswith("FREQ"):
            freq = fc.as_float(header.get(f"CRVAL{i}"))
            if freq:
                return f"{freq / 1e9:.3f} GHz"
    return None


register(ALMAAdapter())
