"""CASA ``tclean`` as a fallback for WSClean, driven by the same :class:`~achird_radio.imaging.wsclean.WSCleanConfig`.

``casatasks`` supports a limited set of Python versions and downloads its measures data on first use. The options map as
closely as the two programs allow; differences are listed in :func:`tclean_arguments`.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from achird_radio.core.errors import InvalidDataError, need
from achird_radio.imaging.wsclean import WSCleanConfig


def tclean_arguments(ms: str | Path, name: str, cfg: WSCleanConfig, specmode: str = "mfs", **override: Any) -> dict[str, Any]:
    """Translate a configuration to ``tclean`` keywords.

    Differences: ``auto_mask``/``auto_threshold`` become ``nsigma`` with the automatic multi-threshold mask off; joined-channel
    deconvolution becomes ``mtmfs`` Taylor terms; WSClean's gridders become ``wproject``.
    """
    cfg.check()
    if cfg.primary_beam:
        raise InvalidDataError("EveryBeam primary beams exist only in WSClean; correct the tclean image with achird_radio.imaging.primary_beam.")
    w = cfg.weight.split()
    mtmfs = cfg.join_channels and specmode == "mfs"
    kw: dict[str, Any] = {
        "vis": str(ms), "imagename": name, "imsize": [cfg.size, cfg.size], "cell": [f"{cfg.scale_arcsec}arcsec"], "specmode": specmode,
        "gridder": "wproject", "wprojplanes": -1, "weighting": w[0], "robust": float(w[1]) if len(w) > 1 else 0.5,
        "stokes": cfg.pol, "niter": cfg.niter, "gain": 0.1, "cyclefactor": 1.0 / max(cfg.mgain, 0.05), "pblimit": -0.01,
        "deconvolver": "mtmfs" if mtmfs else "multiscale" if cfg.multiscale else "hogbom",
        "threshold": f"{cfg.threshold_jy}Jy" if cfg.threshold_jy else "", "nsigma": cfg.auto_mask or 0.0, "interactive": False,
        "savemodel": "modelcolumn" if cfg.update_model else "none", "datacolumn": "data" if cfg.column == "DATA" else "corrected",
    }
    if mtmfs:
        kw["nterms"] = cfg.fit_spectral_pol or 2
    if cfg.multiscale:
        kw["scales"] = [0, 6, 18, 54]
    lo, hi = cfg.min_uv_l, cfg.max_uv_l
    if lo or hi:
        kw["uvrange"] = f"{lo or 0:g}~{hi:g}lambda" if hi else f">{lo:g}lambda"
    if cfg.taper_arcsec:
        kw["uvtaper"] = [f"{cfg.taper_arcsec}arcsec"]
    if cfg.beam_size_arcsec:
        kw["restoringbeam"] = [f"{cfg.beam_size_arcsec}arcsec"]
    return {**kw, **override}


def image(ms: str | Path, out_prefix: str | Path, cfg: WSCleanConfig, specmode: str = "mfs", **override: Any) -> Path:
    """Run ``tclean`` and export the restored image to ``<prefix>-image.fits``."""
    tasks = need("casatasks", "casa", "imaging with tclean")
    out = Path(out_prefix).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    kw = tclean_arguments(Path(ms).resolve(), str(out), cfg, specmode, **override)
    tasks.tclean(**kw)
    src = Path(str(out) + (".image.tt0" if kw["deconvolver"] == "mtmfs" else ".image"))
    if not src.exists():
        raise InvalidDataError(f"tclean did not write {src}; see the CASA log.")
    fits = out.with_name(out.name + "-image.fits")
    tasks.exportfits(imagename=str(src), fitsimage=str(fits), overwrite=True)
    return fits
