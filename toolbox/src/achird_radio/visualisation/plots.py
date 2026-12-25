"""Static figures for papers and reports.

Magnitudes use one hue from light to dark; signed quantities use blue and red around a neutral grey; series use a fixed colour order that was checked for colour-blind readers. Every figure made from synthetic data
carries a label that says so.
"""

from __future__ import annotations

from collections.abc import Sequence
from contextlib import AbstractContextManager
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import AsinhNorm, LinearSegmentedColormap, LogNorm, Normalize, TwoSlopeNorm
from matplotlib.figure import Figure

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import RadioImage

SERIES = ("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
INK, MUTED, GRID, SURFACE = "#191919", "#666666", "#e4e4e4", "#ffffff"
SEQUENTIAL = LinearSegmentedColormap.from_list("achird_radio_blue", ["#ffffff", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e", "#071f42"])
DIVERGING = LinearSegmentedColormap.from_list("achird_radio_blue_red", ["#0e3d7e", "#257de0", "#9dc8f7", "#efefef", "#f4a9a9", "#dc3c3d", "#7d1718"])
SEQUENTIAL, DIVERGING = SEQUENTIAL.with_extremes(bad="#d9d9d9"), DIVERGING.with_extremes(bad="#d9d9d9")
MARKERS = ("o", "s", "D", "^", "v", "P", "X", "*")

_RC = {"font.size": 9, "axes.titlesize": 10, "axes.labelsize": 9, "axes.edgecolor": MUTED, "axes.linewidth": 0.8, "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTED, "ytick.color": MUTED,
       "xtick.labelcolor": INK, "ytick.labelcolor": INK, "axes.grid": False, "grid.color": GRID, "grid.linewidth": 0.7, "legend.frameon": False, "legend.fontsize": 8, "lines.linewidth": 1.6,
       "lines.solid_capstyle": "round", "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE, "axes.titlelocation": "left", "pdf.fonttype": 42, "svg.fonttype": "none"}


def style() -> AbstractContextManager:
    """Settings for all figures of the toolbox, for use in a ``with`` block."""
    # Load the plotting backend first. The notebook backend switches interactive display on while it loads; inside the block, that would be undone at the end and only the first figure would be shown.
    plt.draw_if_interactive()
    return mpl.rc_context(_RC)


def _synthetic(fig: Figure, flag: bool) -> None:
    if flag:
        fig.supxlabel("SYNTHETIC DATA, not an observation", x=0.99, ha="right", fontsize=7, color=MUTED)  # a supxlabel gets its own space in the layout


def _axes(figsize=(5.2, 3.4), **kw):
    fig, ax = plt.subplots(figsize=figsize, layout="constrained", **kw)
    for a in np.atleast_1d(ax).ravel():
        a.spines[["top", "right"]].set_visible(False)
        a.grid(True, axis="y")
        a.set_axisbelow(True)
    return fig, ax


def image(img: RadioImage, *, title: str = "", contours: RadioImage | None = None, levels: Sequence[float] | None = None, vmin: float | None = None, vmax: float | None = None, stretch: str = "asinh", diverging: bool = False,
          center_value: float = 0.0, scale_bar_arcsec: float | None = None, markers=None, label: str | None = None, figsize: tuple[float, float] = (5.4, 4.6)) -> Figure:
    """Image with sky coordinates, beam, colour bar and optional contours from another image (reprojected by matplotlib through its WCS).

    ``stretch`` is linear, asinh or log. Limits default to −3σ and the 99.9th percentile; pixels beyond them are clipped, and the colour bar shows that with arrows. ``diverging=True`` is meant for signed quantities such as velocity, RM or spectral index.
    Contour levels default to 3σ·2ⁿ with one negative level at −3σ, dashed. ``markers`` is a table with ra and dec.
    """
    from achird_radio.imaging.mosaic import robust_rms

    if img.is_cube:
        raise InvalidDataError("Pick a channel or a moment first.")
    d = np.asarray(img.data, float)
    fin = d[np.isfinite(d)]
    if len(fin) == 0:
        raise InvalidDataError("The image is blank.")
    with style():
        fig = plt.figure(figsize=figsize, layout="constrained")
        ax = fig.add_subplot(projection=img.wcs)
        if diverging:
            r = max(np.percentile(np.abs(fin - center_value), 99.5), 1e-30)
            lo, hi = center_value - r if vmin is None else vmin, center_value + r if vmax is None else vmax
            norm, cmap = TwoSlopeNorm(center_value, lo, hi), DIVERGING
        else:
            s = robust_rms(d)
            lo = (-3 * s if s > 0 else float(fin.min())) if vmin is None else vmin
            hi = max(float(np.percentile(fin, 99.9)), lo + 1e-12) if vmax is None else vmax
            if stretch == "log":
                norm = LogNorm(max(lo, s if s > 0 else hi / 1e3), hi)
            elif stretch == "asinh":
                norm = AsinhNorm(linear_width=max(3 * s, (hi - lo) / 1e3), vmin=lo, vmax=hi)
            elif stretch == "linear":
                norm = Normalize(lo, hi)
            else:
                raise InvalidDataError("stretch must be linear, asinh or log.")
            cmap = SEQUENTIAL
        m = ax.imshow(d, origin="lower", cmap=cmap, norm=norm, interpolation="nearest")
        ext = {(True, True): "both", (True, False): "min", (False, True): "max", (False, False): "neither"}[(bool(fin.min() < lo), bool(fin.max() > hi))]
        cb = fig.colorbar(m, ax=ax, pad=0.02, fraction=0.05, extend=ext)
        cb.outline.set_visible(False)
        if isinstance(norm, AsinhNorm):  # the default ticks collide near zero
            cb.set_ticks(_asinh_ticks(norm))
            cb.ax.yaxis.set_major_formatter(lambda v, _: f"{v:.3g}")
            cb.minorticks_off()
        cb.set_label(label or img.unit)
        if contours is not None:
            s = robust_rms(contours.data)
            lv = list(levels) if levels is not None else [-3 * s, *(3 * s * 2.0 ** np.arange(0, 12))]
            lv = [x for x in lv if x < np.nanmax(contours.data)]
            ax.contour(np.asarray(contours.data, float), levels=lv, colors=INK, linewidths=0.8, linestyles=["dashed" if x < 0 else "solid" for x in lv], transform=ax.get_transform(contours.wcs))
            ax.set_xlim(-0.5, d.shape[1] - 0.5)
            ax.set_ylim(-0.5, d.shape[0] - 0.5)
        if markers is not None and len(markers):
            ax.scatter(np.asarray(getattr(markers["ra"], "value", markers["ra"])), np.asarray(getattr(markers["dec"], "value", markers["dec"])), transform=ax.get_transform("icrs"), s=140, facecolors="none", edgecolors=SERIES[1], linewidths=1.4, zorder=5)
        beam = (contours or img).beam
        if beam is not None:
            _beam(ax, img, beam)
        if scale_bar_arcsec:
            _bar(ax, img, scale_bar_arcsec)
        ax.coords[0].set_axislabel("Right ascension (ICRS)")
        ax.coords[1].set_axislabel("Declination (ICRS)")
        ax.set_title(title)
        _synthetic(fig, img.synthetic or bool(contours is not None and contours.synthetic))
    return fig


def _beam(ax, img: RadioImage, beam) -> None:
    from matplotlib.patches import Ellipse, Rectangle

    ny, nx = img.data.shape
    minv = np.linalg.inv(img.wcs.pixel_scale_matrix * 3600)
    val, vec = np.linalg.eigh(minv @ beam.covariance() @ minv.T)
    a, b = 2.3548 * np.sqrt(val[::-1])
    ang = np.degrees(np.arctan2(vec[1, 1], vec[0, 1]))
    pad = 0.6 * a + 0.02 * nx
    if a > 0.4 * nx:
        return
    ax.add_patch(Rectangle((0, 0), 2 * pad, 2 * pad, facecolor=SURFACE, edgecolor=MUTED, linewidth=0.6, zorder=3))
    ax.add_patch(Ellipse((pad, pad), a, b, angle=ang, facecolor=INK, edgecolor="none", zorder=4))


def _bar(ax, img: RadioImage, arcsec: float) -> None:
    import matplotlib.patheffects as pe

    ny, nx = img.data.shape
    n = arcsec / img.pixel_scale[0]
    halo = [pe.withStroke(linewidth=3, foreground=SURFACE)]
    ax.plot([0.95 * nx - n, 0.95 * nx], [0.06 * ny] * 2, color=INK, lw=1.6, path_effects=halo)
    ax.text(0.95 * nx - n / 2, 0.08 * ny, f"{arcsec / 60:g}′" if arcsec >= 60 else f"{arcsec:g}″", ha="center", va="bottom", path_effects=halo)


def spectrum(x: np.ndarray, y: np.ndarray, err: np.ndarray | None = None, models: dict[str, np.ndarray] | None = None, xlabel: str = "Velocity (km/s)", ylabel: str = "Flux density (Jy)", title: str = "", synthetic: bool = False) -> Figure:
    """Spectrum as a step line with its 1σ band, and models as smooth lines."""
    with style():
        fig, ax = _axes()
        o = np.argsort(x)
        x, y = np.asarray(x)[o], np.asarray(y)[o]
        ax.step(x, y, where="mid", color=SERIES[0], label="Data")
        if err is not None:
            e = np.asarray(err)[o]
            ax.fill_between(x, y - e, y + e, step="mid", color=SERIES[0], alpha=0.15, linewidth=0)
        ax.axhline(0, color=MUTED, lw=0.8)
        for (n, m), c in zip((models or {}).items(), SERIES[1:]):
            ax.plot(x, np.asarray(m)[o], color=c, label=n)
        if models:
            ax.legend()
        ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
        _synthetic(fig, synthetic)
    return fig


def pv(s, title: str = "") -> Figure:
    """Position-velocity slice."""
    from achird_radio.imaging.mosaic import robust_rms

    with style():
        fig, ax = plt.subplots(figsize=(5.2, 3.8), layout="constrained")
        r = robust_rms(s.data)
        m = ax.pcolormesh(s.offset, s.velocity, s.data, cmap=SEQUENTIAL, vmin=-3 * r, shading="nearest", rasterized=True)
        cb = fig.colorbar(m, ax=ax, pad=0.02)
        cb.outline.set_visible(False)
        cb.set_label(s.unit)
        ax.set(xlabel="Offset (arcsec)", ylabel="Velocity (km/s)", title=title)
        _synthetic(fig, s.synthetic)
    return fig


def faraday(phi: np.ndarray, spectra: dict[str, np.ndarray], threshold: float | None = None, unit: str = "Jy/beam/RMSF", title: str = "", synthetic: bool = False) -> Figure:
    """Amplitude of one or more Faraday spectra."""
    with style():
        fig, ax = _axes()
        for (n, f), c in zip(spectra.items(), SERIES):
            ax.plot(phi, np.abs(f), color=c, label=n)
        if threshold is not None:
            ax.axhline(threshold, color=MUTED, lw=1.2, dashes=(5, 3), label=f"Threshold, {threshold:.2g}")
        if len(spectra) > 1 or threshold is not None:
            ax.legend()
        ax.set(xlabel="Faraday depth (rad m$^{-2}$)", ylabel=f"|F| ({unit})", title=title)
        ax.set_ylim(bottom=0)
        _synthetic(fig, synthetic)
    return fig


def _asinh_ticks(norm: AsinhNorm) -> list[float]:
    """Zero and round values (1, 3, 10, ...) that lie at least 6 % of the colour bar apart."""
    keep = [0.0] if norm.vmin <= 0 <= norm.vmax else []
    top = int(np.floor(np.log10(norm.vmax)))
    for m in (1.0, 3.0):
        for e in range(top, top - 8, -1):
            for v in (m * 10.0**e, -m * 10.0**e):
                if norm.vmin <= v <= norm.vmax and all(abs(float(norm(v)) - float(norm(k))) > 0.06 for k in keep):
                    keep.append(v)
    return sorted(keep)


def _ref(ax, y: float, text: str) -> None:
    ax.axhline(y, color=MUTED, lw=1.2, dashes=(5, 3))
    ax.annotate(text, (0, y), xycoords=("axes fraction", "data"), ha="left", va="bottom", fontsize=8, color=MUTED, xytext=(4, 2), textcoords="offset points")


def light_curves(mjd: np.ndarray, curves: dict[str, tuple[np.ndarray, np.ndarray]], ylabel: str = "Flux density (Jy/beam)", title: str = "", synthetic: bool = False) -> Figure:
    """Up to four light curves with 1σ errors, one panel each on a shared time axis, because their fluxes usually differ too much for one panel."""
    if not 1 <= len(curves) <= 4:
        raise InvalidDataError("Plot one to four light curves per figure.")
    with style():
        fig, ax = _axes((5.6, 1.4 + 1.3 * len(curves)), nrows=len(curves), sharex=True, squeeze=False)
        t0 = np.floor(np.min(mjd))
        for a, (n, (f, e)) in zip(ax[:, 0], curves.items()):
            a.errorbar(np.asarray(mjd) - t0, f, e, fmt="o", ms=4.5, color=SERIES[0], ecolor=SERIES[0], elinewidth=1, mec=SURFACE, mew=0.6)
            a.axhline(np.nanmean(f), color=MUTED, lw=0.8)
            a.set_title(n, fontsize=8)
        fig.supylabel(ylabel, fontsize=9)
        ax[-1, 0].set_xlabel(f"MJD − {t0:.0f}")
        if title:
            fig.suptitle(title, x=0.01, ha="left", fontsize=10)
        _synthetic(fig, synthetic)
    return fig


def sed(nu: np.ndarray, s: np.ndarray, e: np.ndarray, limit: np.ndarray | None = None, fits: dict | None = None, title: str = "", synthetic: bool = False) -> Figure:
    """Spectral energy distribution with fitted models. Upper limits are drawn as arrows."""
    lim = np.zeros(len(nu), bool) if limit is None else np.asarray(limit, bool)
    with style():
        fig, ax = _axes()
        ax.errorbar(np.asarray(nu)[~lim] / 1e9, np.asarray(s)[~lim], np.asarray(e)[~lim], fmt="o", ms=5, color=INK, elinewidth=1, label="Measurements", zorder=3)
        if lim.any():
            y = np.asarray(s)[lim]
            ax.errorbar(np.asarray(nu)[lim] / 1e9, y, yerr=0.35 * y, uplims=True, fmt="none", ecolor=INK, elinewidth=1, capsize=2, label="Upper limits")
        g = np.geomspace(np.min(nu) / 1.5, np.max(nu) * 1.5, 300)
        for (n, f), c in zip((fits or {}).items(), SERIES):
            ax.plot(g / 1e9, f(g), color=c, label=n)
        ax.set(xscale="log", yscale="log", xlabel="Observed frequency (GHz)", ylabel="Flux density (Jy)", title=title)
        ax.legend()
        _synthetic(fig, synthetic)
    return fig


def comparison(x: np.ndarray, y: np.ndarray, ex=None, ey=None, xlabel: str = "", ylabel: str = "", title: str = "", log: bool = True, synthetic: bool = False) -> Figure:
    """Two measurements of the same quantity against each other, with the line of equality."""
    with style():
        fig, ax = _axes((4.2, 4.0))
        ax.grid(True)
        ax.errorbar(x, y, ey, ex, fmt="o", ms=4, color=SERIES[0], elinewidth=0.7, mec=SURFACE, mew=0.4, alpha=0.85)
        lo, hi = np.nanmin([np.nanmin(x), np.nanmin(y)]), np.nanmax([np.nanmax(x), np.nanmax(y)])
        ax.plot([lo, hi], [lo, hi], color=MUTED, lw=1.2, dashes=(5, 3))
        ax.annotate("dashed line: equal", (0.98, 0.03), xycoords="axes fraction", ha="right", va="bottom", fontsize=8, color=MUTED)
        if log:
            ax.set(xscale="log", yscale="log")
        ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
        _synthetic(fig, synthetic)
    return fig


def source_counts(tables: dict, title: str = "", synthetic: bool = False) -> Figure:
    """Euclidean-normalised counts from :func:`achird_radio.statistics.populations.source_counts`."""
    with style():
        fig, ax = _axes()
        for (n, t), c, m in zip(tables.items(), SERIES[:3], MARKERS):
            k = np.asarray(t["n"]) > 0
            ax.errorbar(np.asarray(t["flux"])[k], np.asarray(t["counts"])[k], [np.asarray(t["e_minus"])[k], np.asarray(t["e_plus"])[k]], fmt=m, ms=5, color=c, elinewidth=1, label=n)
        ax.set(xscale="log", yscale="log", xlabel="Flux density (Jy)", ylabel="$S^{2.5}\\,dN/dS$ (Jy$^{1.5}$ sr$^{-1}$)", title=title)
        if len(tables) > 1:
            ax.legend()
        _synthetic(fig, synthetic)
    return fig


def completeness(bins, title: str = "", synthetic: bool = False) -> Figure:
    """Completeness against flux density with 95 % intervals."""
    with style():
        fig, ax = _axes()
        x, y = np.asarray(bins["flux"]) * 1e3, np.asarray(bins["completeness"])
        ax.fill_between(x, np.asarray(bins["ci_lo"]), np.asarray(bins["ci_hi"]), color=SERIES[0], alpha=0.12, linewidth=0)
        ax.plot(x, y, "-o", ms=4.5, color=SERIES[0])
        _ref(ax, 0.95, "95 %")
        ax.set(xscale="log", ylim=(0, 1.05), xlabel="Injected flux density (mJy)", ylabel="Fraction recovered", title=title)
        _synthetic(fig, synthetic)
    return fig


def pulse(fb, dm: float, time_s: float, window_s: float = 0.2, title: str = "") -> Figure:
    """Dedispersed pulse: summed profile above the dynamic spectrum, which is averaged to about 64 channels and at most 200 time bins."""
    from achird_radio.time_domain.singlepulse import dedispersed

    d = dedispersed(fb, dm)
    a, b = max(0, int((time_s - window_s / 2) / fb.tsamp)), int((time_s + window_s / 2) / fb.tsamp)
    ref = np.nanmean(d, 1, keepdims=True), np.nanstd(d, 1, keepdims=True)
    z = ((d - ref[0]) / np.where(ref[1] > 0, ref[1], np.nan))[:, a:b]
    ft, fc = max(1, z.shape[1] // 200), max(1, z.shape[0] // 64)
    z = z[:z.shape[0] // fc * fc, :z.shape[1] // ft * ft]
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)  # masked channels average to NaN
        w = np.nanmean(np.nanmean(z.reshape(-1, fc, z.shape[1]), 1).reshape(-1, z.shape[1] // ft, ft), 2)
    t = ((a + (np.arange(w.shape[1]) + 0.5) * ft) * fb.tsamp - time_s) * 1e3
    f = fb.freq[:len(w) * fc].reshape(-1, fc).mean(1)
    with style():
        fig, (p, ax) = plt.subplots(2, 1, figsize=(5.0, 4.6), layout="constrained", sharex=True, height_ratios=(1, 2.2))
        p.step(t, np.nansum(w, 0), where="mid", color=SERIES[0])
        p.spines[["top", "right"]].set_visible(False)
        p.set_ylabel("Summed (arb.)")
        p.set_title(title or f"DM {dm:.1f} pc cm$^{{-3}}$")
        lim = np.nanpercentile(np.abs(w), 99.5)
        ax.pcolormesh(t, f, w, cmap=SEQUENTIAL, vmin=-lim / 3, vmax=lim, shading="nearest", rasterized=True)
        ax.set(xlabel="Time (ms)", ylabel="Frequency (MHz)")
        _synthetic(fig, fb.synthetic)
    return fig


def save(fig: Figure, path: str | Path, formats: Sequence[str] = ("png", "pdf"), dpi: int = 200) -> list[Path]:
    """Save in several formats next to each other and close the figure."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    out = [path.with_suffix(f".{f}") for f in formats]
    for p in out:
        fig.savefig(p, dpi=dpi)
    plt.close(fig)
    return out
