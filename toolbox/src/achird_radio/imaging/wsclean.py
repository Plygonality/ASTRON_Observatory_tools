"""Typed interface to WSClean (Offringa et al. 2014, MNRAS 444, 606).

:class:`WSCleanConfig` covers the options a public-data reduction normally needs, checks combinations that WSClean would
accept but that give a wrong or useless image, and turns into an argument list. Anything else goes into ``extra``.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, replace
from pathlib import Path

from astropy.io import fits

from achird_radio.core import ms as msio
from achird_radio.core.errors import ExternalToolError, InvalidDataError
from achird_radio.core.external import ToolResult, ToolRunner


@dataclass(frozen=True)
class WSCleanConfig:
    size: int = 2048
    scale_arcsec: float = 1.5
    weight: str = "briggs -0.5"  # "natural", "uniform" or "briggs R"
    pol: str = "I"  # "I", "IQUV", "QU", ...
    column: str | None = None  # default: CORRECTED_DATA if present, otherwise DATA
    niter: int = 0
    mgain: float = 0.8
    auto_threshold: float | None = 1.0  # σ, final threshold within the automatic mask
    auto_mask: float | None = 3.0  # σ, below which no new components are added
    threshold_jy: float | None = None
    multiscale: bool = False
    channels_out: int = 1
    join_channels: bool = False
    fit_spectral_pol: int | None = None
    taper_arcsec: float | None = None
    beam_size_arcsec: float | None = None  # force a circular restoring beam
    min_uv_l: float | None = None
    max_uv_l: float | None = None
    primary_beam: bool = False  # EveryBeam correction; LOFAR and a few other telescopes only
    gridder: str = "wgridder"  # "wgridder", "idg" or "wstacking"
    idg_mode: str | None = None  # "cpu", "gpu" or "hybrid"
    threads: int | None = None
    abs_mem_gb: float | None = None
    parallel_deconvolution: int | None = None
    fits_mask: str | None = None
    save_source_list: bool = False
    no_dirty: bool = False
    update_model: bool = True
    join_polarizations: bool = False
    squared_channel_joining: bool = False
    reuse_psf: str | None = None
    extra: tuple[str, ...] = ()

    def check(self) -> None:
        if self.size < 64 or self.size % 2:
            raise InvalidDataError("size must be an even number of at least 64 pixels.")
        w = self.weight.split()
        if w[0] not in ("natural", "uniform", "briggs") or (w[0] == "briggs") != (len(w) == 2):
            raise InvalidDataError(f"weight must be 'natural', 'uniform' or 'briggs <robust>', not {self.weight!r}.")
        if w[0] == "briggs" and not -2 <= float(w[1]) <= 2:
            raise InvalidDataError("The Briggs robust parameter must lie between -2 and 2.")
        if not 0 < self.mgain <= 1:
            raise InvalidDataError("mgain must lie in (0, 1].")
        if self.join_channels and self.channels_out < 2:
            raise InvalidDataError("join_channels needs channels_out of at least 2.")
        if self.fit_spectral_pol is not None and (not self.join_channels or self.fit_spectral_pol > self.channels_out):
            raise InvalidDataError("fit_spectral_pol needs join_channels and no more terms than output channels.")
        if self.auto_mask is not None and self.auto_threshold is not None and self.auto_mask < self.auto_threshold:
            raise InvalidDataError("auto_mask must not be below auto_threshold.")
        if self.squared_channel_joining and set(self.pol) & {"I"}:
            raise InvalidDataError("squared_channel_joining is meant for Q and U; with Stokes I it biases the clean components.")
        if self.idg_mode and self.gridder != "idg":
            raise InvalidDataError("idg_mode needs gridder='idg'.")

    def arguments(self, name: str) -> list[str]:
        self.check()
        a = ["-name", name, "-size", str(self.size), str(self.size), "-scale", f"{self.scale_arcsec:g}asec",
             "-weight", *self.weight.split(), "-pol", self.pol.lower(), "-gridder", self.gridder]
        if self.column:
            a += ["-data-column", self.column]
        if self.niter > 0:
            a += ["-niter", str(self.niter), "-mgain", f"{self.mgain:g}"]
            for flag, v in (("-auto-threshold", self.auto_threshold), ("-auto-mask", self.auto_mask), ("-threshold", self.threshold_jy)):
                if v is not None:
                    a += [flag, f"{v:g}"]
            if self.multiscale:
                a.append("-multiscale")
            if self.parallel_deconvolution:
                a += ["-parallel-deconvolution", str(self.parallel_deconvolution)]
            if self.fits_mask:
                a += ["-fits-mask", self.fits_mask]
            if self.save_source_list:
                a.append("-save-source-list")
        if self.channels_out > 1:
            a += ["-channels-out", str(self.channels_out)]
        if self.join_channels:
            a.append("-join-channels")
        if self.fit_spectral_pol is not None:
            a += ["-fit-spectral-pol", str(self.fit_spectral_pol)]
        if self.join_polarizations:
            a.append("-join-polarizations")
        if self.squared_channel_joining:
            a.append("-squared-channel-joining")
        for flag, v in (("-taper-gaussian", self.taper_arcsec), ("-beam-size", self.beam_size_arcsec)):
            if v is not None:
                a += [flag, f"{v:g}asec"]
        for flag, v in (("-minuv-l", self.min_uv_l), ("-maxuv-l", self.max_uv_l), ("-j", self.threads), ("-abs-mem", self.abs_mem_gb),
                        ("-reuse-psf", self.reuse_psf), ("-idg-mode", self.idg_mode)):
            if v is not None:
                a += [flag, f"{v:g}" if isinstance(v, float) else str(v)]
        if self.primary_beam:
            a.append("-apply-primary-beam")
        if self.no_dirty:
            a.append("-no-dirty")
        if not self.update_model:
            a.append("-no-update-model-required")
        return [*a, *self.extra]


def suggest_geometry(ms: str | Path, field_of_view_deg: float, pixels_per_beam: float = 4.0, spw: int = 0) -> dict[str, float]:
    """Pixel scale and image size for a field of view. The size is even with only factors 2, 3 and 5, for fast FFTs."""
    res = msio.info(ms).resolution_arcsec(spw)
    scale = float(f"{res / pixels_per_beam:.2g}")
    n = math.ceil(field_of_view_deg * 3600 / scale)

    def smooth(k: int) -> bool:
        for p in (2, 3, 5):
            while k % p == 0:
                k //= p
        return k == 1

    n += n % 2
    while not smooth(n):
        n += 2
    return {"size": max(64, n), "scale_arcsec": scale, "resolution_arcsec": res}


PRESETS: dict[str, WSCleanConfig] = {
    # LoTSS-like products: Shimwell et al. 2019, 2022. Real LoTSS images also need direction-dependent calibration.
    "lofar-hba-6arcsec": WSCleanConfig(20000, 1.5, "briggs -0.5", niter=100000, multiscale=True, channels_out=6, join_channels=True,
                                       fit_spectral_pol=3, min_uv_l=80, beam_size_arcsec=6.0, parallel_deconvolution=2500),
    "lofar-hba-20arcsec": WSCleanConfig(6000, 4.5, "briggs -0.25", niter=100000, multiscale=True, channels_out=6, join_channels=True,
                                        fit_spectral_pol=3, min_uv_l=80, taper_arcsec=18.0, beam_size_arcsec=20.0),
    "lofar-lba-15arcsec": WSCleanConfig(6000, 4.0, "briggs -0.3", niter=50000, multiscale=True, channels_out=6, join_channels=True,
                                        fit_spectral_pol=3, min_uv_l=30, beam_size_arcsec=15.0),
    "apertif-continuum": WSCleanConfig(3072, 4.0, "briggs 0", niter=20000, multiscale=True, channels_out=4, join_channels=True,
                                       fit_spectral_pol=2),
    "vla-l-band": WSCleanConfig(4096, 1.0, "briggs 0", niter=50000, multiscale=True, channels_out=8, join_channels=True, fit_spectral_pol=3),
    "qu-cube": WSCleanConfig(3200, 4.5, "briggs -0.25", "QU", niter=10000, channels_out=480, join_channels=True, join_polarizations=True,
                             squared_channel_joining=True, min_uv_l=80, beam_size_arcsec=20.0, update_model=False),
    "quicklook": WSCleanConfig(1024, 6.0, "briggs 0", niter=1000, auto_threshold=3.0, auto_mask=5.0),
}


def preset(name: str, **changes) -> WSCleanConfig:
    if name not in PRESETS:
        raise InvalidDataError(f"Unknown preset {name!r}; available: {sorted(PRESETS)}.")
    return replace(PRESETS[name], **changes)


@dataclass
class ImagingResult:
    image: Path
    products: dict[str, Path]  # image, residual, model, psf, dirty, sources, with -pb variants
    channel_images: list[Path]
    tool: ToolResult

    def pol(self, p: str) -> Path:
        q = self.image.with_name(self.image.name.replace("-I-image", f"-{p}-image"))
        if not q.exists():
            raise ExternalToolError(f"WSClean did not write a Stokes {p} image ({q.name}).")
        return q


def _temp(sets: Sequence[Path], folder: Path) -> list[str]:
    """Keep WSClean's temporary files in the output folder. By default it writes them next to the Measurement Set, which may be a read-only archive, and is not writable in a container.

    WSClean names them after the Measurement Set, so sets with equal names need the default.
    """
    return ["-temp-dir", str(folder)] if len({p.name for p in sets}) == len(sets) else []


def image(ms: str | Path | Sequence[str | Path], out_prefix: str | Path, cfg: WSCleanConfig, runner: ToolRunner | None = None,
          timeout: float | None = None) -> ImagingResult:
    """Run WSClean and collect its products. The log is written to ``<prefix>-wsclean.log``."""
    sets = [Path(m).resolve() for m in ([ms] if isinstance(ms, (str, Path)) else ms)]
    if not sets:
        raise InvalidDataError("No Measurement Set was given.")
    for m in sets:
        if not (m / "table.dat").exists():
            raise InvalidDataError(f"{m} is not a Measurement Set.")
    out = Path(out_prefix).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    before = {p: p.stat().st_mtime_ns for p in out.parent.glob(f"{out.name}-*.fits")}
    mounts: list[str | Path] = [*sets, out.parent, *([cfg.fits_mask] if cfg.fits_mask else [])]
    r = (runner or ToolRunner.from_environment()).run(["wsclean", *cfg.arguments(str(out)), *_temp(sets, out.parent), *map(str, sets)], cwd=out.parent, mounts=mounts,
                                                      log=out.parent / f"{out.name}-wsclean.log", timeout=timeout)
    # Only files written by this run count, so a stale image can never pass for a new one.
    new = {p for p in out.parent.glob(f"{out.name}-*.fits") if before.get(p) != p.stat().st_mtime_ns}
    if any(msio.info(m).synthetic for m in sets):
        for p in new:
            fits.setval(p, "SYNTHET", value=True, comment="synthetic data, not an observation")
    mid = "-MFS" if cfg.channels_out > 1 else ""
    pol = f"-{cfg.pol[0]}" if len(cfg.pol) > 1 else ""
    products = {}
    for kind in ("image", "residual", "model", "psf", "dirty"):
        for pb in ("", "-pb"):
            stem = out.with_name(f"{out.name}{mid}{'' if kind == 'psf' else pol}-{kind}{pb}.fits")
            if stem in new:
                products[kind + pb] = stem
    src = out.with_name(f"{out.name}-sources.txt")
    if src.exists():
        products["sources"] = src
    main = products.get("image-pb", products.get("image"))
    if main is None:
        raise ExternalToolError(f"WSClean finished without writing an image. See {r.log}.\n{r.tail}")
    chan = sorted(p for p in new if p.name.startswith(f"{out.name}-0") and p.name.endswith("-image.fits"))
    return ImagingResult(main, products, chan, r)


def predict(ms: str | Path, model_prefix: str | Path, cfg: WSCleanConfig, runner: ToolRunner | None = None) -> ToolResult:
    """Fill MODEL_DATA from ``<prefix>-model.fits`` images."""
    m, pre = Path(ms).resolve(), Path(model_prefix).resolve()
    a = ["wsclean", "-predict", "-name", str(pre), "-gridder", cfg.gridder, "-pol", cfg.pol.lower()]
    if cfg.channels_out > 1:
        a += ["-channels-out", str(cfg.channels_out)]
    return (runner or ToolRunner.from_environment()).run([*a, *_temp([m], pre.parent), str(m)], cwd=pre.parent, mounts=[m, pre.parent])


def stack_channels(paths: Sequence[str | Path], out: str | Path) -> Path:
    """Combine per-channel WSClean images into one cube at the common beam. Empty channels become NaN planes."""
    import numpy as np

    from achird_radio.core.image import RadioImage, common_beam, convolve_to_beam, read_image

    imgs = [read_image(p) for p in paths]
    if len(imgs) < 2:
        raise InvalidDataError("A cube needs at least two channel images.")
    ok = [i.beam is not None and np.nanmax(np.abs(i.data)) > 0 for i in imgs]
    if not any(ok):
        raise InvalidDataError("All channel images are empty.")
    beam = common_beam([i.beam for i, k in zip(imgs, ok) if k])
    data = np.stack([convolve_to_beam(i, beam).data if k else np.full(i.data.shape, np.nan) for i, k in zip(imgs, ok)])
    f = np.array([i.require_freq() for i in imgs])
    order = np.argsort(f)
    ref = imgs[ok.index(True)]
    return RadioImage(data[order], ref.wcs, ref.header, beam, f[order], ref.unit, ref.stokes).write(
        out, f"{len(paths)} channel images convolved to {beam.maj:.2f} x {beam.min:.2f} arcsec")
