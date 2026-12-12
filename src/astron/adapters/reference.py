"""Published instrument reference values (pixel scale, PSF FWHM).

These numbers are *reference* values for sizing detection kernels and
apertures. They are not measurements of a particular exposure: the actual
PSF depends on position, colour, focus, and jitter. Wherever a file provides
its own value, or the PSF can be measured from stars in the image
(``astron.processing.psf.measure_psf_fwhm``), that value takes precedence and
the run record says which one was used.

All values are approximate and quoted with their source. Verify them against
the instrument handbook for precise work.
"""

from __future__ import annotations

from astron.models.observation import MISSING, SourcedValue

ROMAN_WFI_PIXEL_ARCSEC = 0.11
_ROMAN_SRC = "Roman WFI technical information (as cited in NGRST audit A-09), approximate"
ROMAN_WFI_FWHM_ARCSEC = {
    "F062": 0.058, "F087": 0.073, "F106": 0.087, "F129": 0.106,
    "F146": 0.105, "F158": 0.128, "F184": 0.146, "F213": 0.169,
}

_JWST_SRC = "JWST User Documentation (JDox) PSF tables, approximate empirical FWHM"
NIRCAM_FWHM_ARCSEC = {
    "F070W": 0.023, "F090W": 0.030, "F115W": 0.037, "F140M": 0.046, "F150W": 0.049,
    "F162M": 0.053, "F182M": 0.058, "F200W": 0.064, "F210M": 0.067, "F250M": 0.081,
    "F277W": 0.088, "F300M": 0.097, "F335M": 0.106, "F356W": 0.114, "F360M": 0.114,
    "F410M": 0.133, "F430M": 0.138, "F444W": 0.140, "F460M": 0.150, "F480M": 0.157,
}
MIRI_FWHM_ARCSEC = {
    "F560W": 0.207, "F770W": 0.269, "F1000W": 0.328, "F1130W": 0.375, "F1280W": 0.420,
    "F1500W": 0.488, "F1800W": 0.591, "F2100W": 0.674, "F2550W": 0.803,
}

_HST_SRC = "HST instrument handbooks (WFC3, ACS), approximate core FWHM"
HST_FWHM_ARCSEC = {
    ("WFC3", "UVIS"): 0.075,
    ("WFC3", "IR"): 0.15,
    ("ACS", "WFC"): 0.09,
    ("ACS", "HRC"): 0.06,
}

EUCLID_VIS_FWHM_ARCSEC = 0.17  # requirement-level value; Euclid Collaboration overview papers


def roman_fwhm(filter_name: str | None) -> SourcedValue:
    value = ROMAN_WFI_FWHM_ARCSEC.get((filter_name or "").upper())
    return SourcedValue(value, _ROMAN_SRC) if value else MISSING


def jwst_fwhm(instrument: str | None, filter_name: str | None) -> SourcedValue:
    inst = (instrument or "").upper()
    filt = (filter_name or "").upper()
    table = NIRCAM_FWHM_ARCSEC if inst == "NIRCAM" else MIRI_FWHM_ARCSEC if inst == "MIRI" else {}
    value = table.get(filt)
    return SourcedValue(value, _JWST_SRC) if value else MISSING


def hst_fwhm(instrument: str | None, detector: str | None) -> SourcedValue:
    value = HST_FWHM_ARCSEC.get(((instrument or "").upper(), (detector or "").upper()))
    return SourcedValue(value, _HST_SRC) if value else MISSING
