"""Conversion between Measurement Sets, FITS and CASA images.

=======================  =================================  ===============================
Conversion               Function                           Uses
=======================  =================================  ===============================
CASA image to FITS       :func:`casa_image_to_fits`         python-casacore
FITS to CASA image       :func:`fits_to_casa_image`         python-casacore
MS to UVFITS             :func:`ms_to_uvfits`               CASA ``exportuvfits``
UVFITS to MS             :func:`uvfits_to_ms`               CASA ``importuvfits``
SDM/ASDM to MS           :func:`asdm_to_ms`                 CASA ``importasdm``
FITS-IDI to MS           :func:`fitsidi_to_ms`              CASA ``importfitsidi``
=======================  =================================  ===============================
"""

from __future__ import annotations

from pathlib import Path

from achird_radio.core.errors import InvalidDataError, need


def _target(dst: str | Path, overwrite: bool) -> Path:
    dst = Path(dst)
    if dst.exists():
        if not overwrite:
            raise InvalidDataError(f"{dst} exists; pass overwrite=True to replace it.")
        if dst.is_dir():
            raise InvalidDataError(f"{dst} is a directory data set; remove it yourself before converting.")
        dst.unlink()
    dst.parent.mkdir(parents=True, exist_ok=True)
    return dst


def casa_image_to_fits(src: str | Path, dst: str | Path, overwrite: bool = False) -> Path:
    images = need("casacore.images", "ms", "CASA image conversion")
    dst = _target(dst, overwrite)
    images.image(str(src)).tofits(str(dst), overwrite=False)
    return dst


def fits_to_casa_image(src: str | Path, dst: str | Path) -> Path:
    images = need("casacore.images", "ms", "CASA image conversion")
    dst = _target(dst, False)
    images.image(str(src)).saveas(str(dst))
    return dst


def _casa(task: str, **kw) -> None:
    tasks = need("casatasks", "casa", f"the CASA task {task}")
    getattr(tasks, task)(**kw)


def ms_to_uvfits(ms: str | Path, dst: str | Path, datacolumn: str = "corrected", overwrite: bool = False) -> Path:
    dst = _target(dst, overwrite)
    _casa("exportuvfits", vis=str(ms), fitsfile=str(dst), datacolumn=datacolumn)
    return dst


def uvfits_to_ms(src: str | Path, ms: str | Path) -> Path:
    ms = _target(ms, False)
    _casa("importuvfits", fitsfile=str(src), vis=str(ms))
    return ms


def asdm_to_ms(asdm: str | Path, ms: str | Path, with_pointing_correction: bool = True) -> Path:
    ms = _target(ms, False)
    _casa("importasdm", asdm=str(asdm), vis=str(ms), with_pointing_correction=with_pointing_correction)
    return ms


def fitsidi_to_ms(files: list[str | Path], ms: str | Path) -> Path:
    ms = _target(ms, False)
    _casa("importfitsidi", fitsidifile=[str(f) for f in files], vis=str(ms))
    return ms
