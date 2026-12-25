"""TESS adapter: light curves, target pixel files, and calibrated FFIs.

* ``*_lc.fits`` (SPOC 2-min/20-s) and HLSP light curves with a ``LIGHTCURVE``
  extension → :class:`LightCurve`. ``PDCSAP_FLUX`` is used by default;
  ``flux_column='SAP_FLUX'`` selects simple aperture photometry. The column
  name is recorded so the two are never mixed.
* ``*_tp.fits`` target pixel files (and TESScut cutouts) → :class:`LightCurve`
  built by ACHIRD from the pipeline optimal aperture (``APERTURE`` bit 2).
  The result is labelled ``ACHIRD_SUM_IN_PIPELINE_APERTURE``; it is not SPOC
  photometry and has no background correction beyond what is in ``FLUX``.
* Calibrated FFIs (``*_ffic.fits``): extension 1 image, extension 2
  uncertainty → :class:`Observation`.

Times stay in BTJD (BJD − 2457000, TDB) as written by SPOC; the offset is
recorded. QUALITY bits use the TESS dictionary in :mod:`achird.core.dq`.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from achird.adapters import fits_common as fc
from achird.adapters.base import ObservatoryAdapter, classify_kind, read_acquisition_record, register
from achird.adapters.generic_fits import build_image_observation
from achird.core.dq import tess_quality_dictionary
from achird.core.errors import UnsupportedProductError
from achird.core.provenance import ProvenanceRecord
from achird.core.vocabulary import ImplementationStatus
from achird.models.timeseries import LightCurve

TESS_PIXEL_ARCSEC = 21.0


def read_lightcurve_fits(path: Path, adapter: ObservatoryAdapter, observatory: str,
                         flux_column: str | None = None, synthetic: bool = False,
                         quality_dictionary=None) -> LightCurve:
    with fc.open_fits(path) as (hdul, sha, nbytes):
        primary = hdul[0].header
        hdu = fc.find_hdu(hdul, "LIGHTCURVE")
        if hdu is None:
            raise UnsupportedProductError(f"{path.name} has no LIGHTCURVE extension.")
        data = hdu.data
        names = {n.upper(): n for n in data.columns.names}
        column = (flux_column or ("PDCSAP_FLUX" if "PDCSAP_FLUX" in names else "SAP_FLUX" if "SAP_FLUX" in names else "FLUX")).upper()
        if column not in names or "TIME" not in names:
            raise UnsupportedProductError(f"{path.name}: column {column} or TIME missing. Columns: {sorted(names)}.")
        err_name = names.get(column + "_ERR") or names.get("FLUX_ERR")
        q_name = names.get("QUALITY")
        unit = data.columns[names[column]].unit or fc.clean(hdu.header.get(f"TUNIT{data.columns.names.index(names[column]) + 1}"))
        acquisition = read_acquisition_record(path, sha)
        kind, note = classify_kind(acquisition, synthetic=synthetic, observatory=observatory)
        bjdref = fc.as_float(hdu.header.get("BJDREFI"))
        frac = fc.as_float(hdu.header.get("BJDREFF")) or 0.0
        return LightCurve(
            time=np.array(data[names["TIME"]], dtype=float),
            flux=np.array(data[names[column]], dtype=float),
            flux_err=None if err_name is None else np.array(data[err_name], dtype=float),
            quality=None if q_name is None else np.array(data[q_name]),
            quality_dictionary=quality_dictionary if q_name else None,
            observatory=observatory, data_kind=kind,
            provenance=ProvenanceRecord(str(path.resolve()), path.name, sha, nbytes, adapter.name, adapter.version,
                                        archive=(acquisition or {}).get("archive"),
                                        archive_id=(acquisition or {}).get("archive_id"), reader="astropy.io.fits",
                                        notes=[note]),
            time_format="BTJD" if bjdref == 2457000 else ("BJD-offset" if bjdref else None),
            time_scale=fc.clean(hdu.header.get("TIMESYS")),
            time_offset=(bjdref + frac) if bjdref else None,
            flux_unit=str(unit) if unit else None,
            flux_column=column,
            target=fc.first([primary], "OBJECT", "TICID"),
            ra_deg=fc.as_float(primary.get("RA_OBJ")), dec_deg=fc.as_float(primary.get("DEC_OBJ")),
            band="TESS" if "TESS" in observatory.upper() else None,
            sector=int(primary["SECTOR"]) if "SECTOR" in primary else None,
            metadata={"primary_header": fc.header_subset(primary)},
        )


class TESSAdapter(ObservatoryAdapter):
    name = "tess"
    observatory = "Transiting Exoplanet Survey Satellite"
    status = ImplementationStatus.FULLY_IMPLEMENTED
    supported_products = "SPOC/HLSP light curves (_lc), target pixel files (_tp, TESScut), calibrated FFIs (_ffic)."
    limitations = (
        "TPF light curves are a plain sum in the pipeline aperture, without ACHIRD background modelling.",
        "21 arcsec pixels: blending with neighbours is common; check contamination (CROWDSAP) before interpreting.",
        "Default quality mask removes pointing, momentum-dump, manual and bad-calibration cadences only.",
    )

    def identify(self, path: Path) -> float:
        header = fc.primary_header(path)
        if header is None:
            return 0.0
        return 0.95 if str(header.get("TELESCOP", "")).strip().upper() == "TESS" else 0.0

    def open(self, path: Path, flux_column: str | None = None, **options: Any):
        with fc.open_fits(path) as (hdul, sha, nbytes):
            has_lc = fc.find_hdu(hdul, "LIGHTCURVE") is not None
            tpf = fc.find_hdu(hdul, "TARGETTABLES") or fc.find_hdu(hdul, "PIXELS")
            if tpf is None:
                for hdu in hdul:
                    if hasattr(hdu, "columns") and "FLUX" in [c.upper() for c in hdu.columns.names] and np.ndim(hdu.data["FLUX"]) == 3:
                        tpf = hdu
                        break
        if has_lc:
            return read_lightcurve_fits(path, self, self.observatory, flux_column, quality_dictionary=tess_quality_dictionary())
        if tpf is not None:
            return self._tpf(path)
        return self._ffi(path)

    def _tpf(self, path: Path) -> LightCurve:
        with fc.open_fits(path) as (hdul, sha, nbytes):
            primary = hdul[0].header
            table = hdul[1]
            flux = np.array(table.data["FLUX"], dtype=float)
            err = np.array(table.data["FLUX_ERR"], dtype=float) if "FLUX_ERR" in table.columns.names else None
            aperture_hdu = fc.find_hdu(hdul, "APERTURE")
            if aperture_hdu is None:
                raise UnsupportedProductError(f"{path.name}: no APERTURE extension; cannot choose pixels.")
            aperture = (np.asarray(aperture_hdu.data).astype(np.int64) & 2) != 0
            if not aperture.any():
                raise UnsupportedProductError(f"{path.name}: pipeline aperture is empty.")
            lc_flux = np.nansum(flux[:, aperture], axis=1)
            lc_err = None if err is None else np.sqrt(np.nansum(err[:, aperture] ** 2, axis=1))
            acquisition = read_acquisition_record(path, sha)
            kind, note = classify_kind(acquisition, observatory="TESS")
            bjdref = fc.as_float(table.header.get("BJDREFI"))
            return LightCurve(
                time=np.array(table.data["TIME"], dtype=float), flux=lc_flux, flux_err=lc_err,
                quality=np.array(table.data["QUALITY"]) if "QUALITY" in table.columns.names else None,
                quality_dictionary=tess_quality_dictionary(),
                observatory=self.observatory, data_kind=kind,
                provenance=ProvenanceRecord(str(path.resolve()), path.name, sha, nbytes, self.name, self.version,
                                            archive=(acquisition or {}).get("archive"),
                                            archive_id=(acquisition or {}).get("archive_id"),
                                            reader="astropy.io.fits", notes=[note]),
                time_format="BTJD" if bjdref == 2457000 else None, time_scale=fc.clean(table.header.get("TIMESYS")),
                time_offset=bjdref, flux_unit=fc.clean(table.columns["FLUX"].unit),
                flux_column="ACHIRD_SUM_IN_PIPELINE_APERTURE",
                target=fc.first([primary], "OBJECT", "TICID"),
                ra_deg=fc.as_float(primary.get("RA_OBJ")), dec_deg=fc.as_float(primary.get("DEC_OBJ")),
                band="TESS", sector=int(primary["SECTOR"]) if "SECTOR" in primary else None,
                metadata={"n_aperture_pixels": int(aperture.sum()),
                          "method_note": "Sum of FLUX in pipeline optimal-aperture pixels (APERTURE bit value 2)."},
            )

    def _ffi(self, path: Path):
        with fc.open_fits(path) as (hdul, sha, nbytes):
            primary = hdul[0].header
            if len(hdul) < 2 or hdul[1].data is None or np.ndim(hdul[1].data) != 2:
                raise UnsupportedProductError(f"{path.name}: not a TESS light curve, TPF, or calibrated FFI.")
            err = hdul[2] if len(hdul) > 2 and hdul[2].data is not None and np.shape(hdul[2].data) == np.shape(hdul[1].data) else None
            return build_image_observation(
                path, sha256=sha, nbytes=nbytes, science_hdu=hdul[1], adapter=self, observatory=self.observatory,
                primary=primary, err_hdu=err, err_type="STDDEV", instrument="TESS camera",
                detector=f"camera {primary.get('CAMERA')} ccd {primary.get('CCD')}",
                filter_name="TESS", product_level="FFI", product_type="FFIC",
            )


register(TESSAdapter())
