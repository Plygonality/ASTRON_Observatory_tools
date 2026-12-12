"""Figures. Every figure is stamped with the data kind, so a synthetic or
unverified image can never be mistaken for an observation in a screenshot.

Display stretch: asinh between the 0.5 and 99.7 percentiles of finite pixels
(astropy.visualization). Stretch is for display only; no measurement uses it.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

KIND_COLOURS = {"OBSERVATION": "#1b5e20", "UNVERIFIED": "#e65100", "SIMULATION": "#4a148c", "SYNTHETIC": "#b71c1c"}


def _norm(data: np.ndarray):
    from astropy.visualization import AsinhStretch, ImageNormalize, PercentileInterval

    finite = np.asarray(data)[np.isfinite(data)]
    if finite.size == 0:
        return None
    return ImageNormalize(finite, interval=PercentileInterval(99.2), stretch=AsinhStretch(0.1))


def stamp(fig, data_kind: str, extra: str = "") -> None:
    colour = KIND_COLOURS.get(data_kind, "#333333")
    text = {"SYNTHETIC": "SYNTHETIC DATA - NOT AN OBSERVATION",
            "SIMULATION": "SIMULATED DATA - NOT AN OBSERVATION",
            "UNVERIFIED": "UNVERIFIED PROVENANCE",
            "OBSERVATION": "ARCHIVE OBSERVATION"}.get(data_kind, data_kind)
    fig.text(0.01, 0.005, f"{text}{('  |  ' + extra) if extra else ''}", color=colour, fontsize=7,
             ha="left", va="bottom", weight="bold")


def overview(result, path: Path, max_marks: int = 50) -> Path:
    obs = result.observation
    fig, ax = plt.subplots(figsize=(7.5, 7.5))
    ax.imshow(result.image, origin="lower", cmap="gray", norm=_norm(result.image), interpolation="nearest")
    if result.mask.any():
        ax.contour(result.mask, levels=[0.5], colors="#ff9800", linewidths=0.4)
    if len(result.catalog):
        ax.scatter(result.catalog["x_centroid"], result.catalog["y_centroid"], s=12, facecolors="none",
                   edgecolors="#4fc3f7", linewidths=0.4, label=f"sources ({len(result.catalog)})")
    c = result.candidates.head(max_marks)
    for i, (_, r) in enumerate(c.iterrows()):
        ax.add_patch(plt.Circle((r["x_centroid"], r["y_centroid"]), 8, fill=False, color="#ff5252", lw=0.9))
        ax.text(r["x_centroid"] + 9, r["y_centroid"] + 9, str(i + 1), color="#ff5252", fontsize=7)
    ax.set_title(f"{obs.provenance.filename}\n{obs.observatory} {obs.instrument or ''} {obs.filter_name or ''}", fontsize=9)
    ax.set_xlabel("x [pixel]")
    ax.set_ylabel("y [pixel]")
    if len(result.catalog):
        ax.legend(loc="upper right", fontsize=7)
    stamp(fig, obs.data_kind.value, "orange contour: masked by DQ policy; red: candidates")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def cutout(result, row, path: Path, size: int = 41, title: str = "", inspection: Any = None) -> Path:
    obs = result.observation
    x, y = float(row["x_centroid"]), float(row["y_centroid"])
    h = size // 2
    xi, yi = int(round(x)), int(round(y))
    ny, nx = result.image.shape
    sl = (slice(max(0, yi - h), min(ny, yi + h + 1)), slice(max(0, xi - h), min(nx, xi + h + 1)))
    panels = [("science (bkg-subtracted)", result.image[sl])]
    if obs.dq is not None:
        panels.append(("DQ (non-zero)", (np.asarray(obs.dq[sl]) != 0).astype(float)))
    sd = obs.stddev()
    if sd is not None:
        with np.errstate(invalid="ignore", divide="ignore"):
            panels.append(("S/N per pixel", result.image[sl] / sd[sl]))
    fig, axes = plt.subplots(1, len(panels), figsize=(3.0 * len(panels), 3.3))
    axes = np.atleast_1d(axes)
    extent = (sl[1].start - 0.5, sl[1].stop - 0.5, sl[0].start - 0.5, sl[0].stop - 0.5)
    for ax, (name, d) in zip(axes, panels):
        if name.startswith("DQ"):
            ax.imshow(d, origin="lower", cmap="Oranges", vmin=0, vmax=1, interpolation="nearest", extent=extent)
        else:
            ax.imshow(d, origin="lower", cmap="magma", norm=_norm(d), interpolation="nearest", extent=extent)
        ax.plot(x, y, "+", color="cyan", ms=8, mew=0.8)
        ax.set_title(name, fontsize=8)
        ax.tick_params(labelsize=6)
    sub = f"rank {row.get('anomaly_rank', float('nan')):.1f}  SNR {row.get('snr', float('nan')):.1f}"
    if inspection is not None:
        sub += f"  |  {inspection.status.value}"
    fig.suptitle(f"{title}  ({x:.1f}, {y:.1f})  {sub}", fontsize=8)
    stamp(fig, obs.data_kind.value)
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    fig.savefig(path, dpi=110)
    plt.close(fig)
    return path


def completeness_plot(report: dict, path: Path) -> Path:
    bins = [b for b in report["completeness_by_flux"] if b["completeness"] is not None]
    fig, ax = plt.subplots(figsize=(6, 4))
    if bins:
        x = np.array([np.sqrt(b["flux_lo"] * b["flux_hi"]) for b in bins])
        y = np.array([b["completeness"] for b in bins])
        lo = np.array([b["wilson_95"][0] for b in bins])
        hi = np.array([b["wilson_95"][1] for b in bins])
        ax.fill_between(x, lo, hi, alpha=0.25, color="#1976d2", label="Wilson 95%")
        ax.plot(x, y, "o-", color="#1976d2", label="completeness")
        if report.get("flux_at_50pct_completeness"):
            ax.axvline(report["flux_at_50pct_completeness"], color="#d32f2f", ls="--", lw=0.8, label="50%")
    ax.set_xscale("log")
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlabel(f"injected total flux [{report['observation'].get('unit') or 'image unit'}]")
    ax.set_ylabel("fraction recovered")
    ax.legend(fontsize=7)
    ax.set_title(f"Injection-recovery: {report['observation']['file']}", fontsize=9)
    stamp(fig, report["observation"]["data_kind"], "point sources, " + report["settings"]["profile"])
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return path


def lightcurve_plot(ts: dict, path: Path) -> Path:
    fr = ts["frame"]
    fig, axes = plt.subplots(3, 1, figsize=(8, 7.5))
    axes[0].plot(fr["time"], fr["flux_norm"], ".", ms=1, color="#455a64")
    axes[0].plot(fr["time"], fr["trend"], "-", lw=0.8, color="#ef6c00")
    axes[0].set_ylabel("relative flux")
    for ev in ts["events"][:10]:
        axes[0].axvspan(ev["t_start"], ev["t_end"] + 1e-3, color="#e53935" if ev["type"] == "BRIGHTENING" else "#1e88e5", alpha=0.3)
    axes[1].plot(ts["periodogram"]["frequency_per_d"], ts["periodogram"]["power"], lw=0.6)
    axes[1].set_xscale("log")
    axes[1].set_xlabel("frequency [1/d]")
    axes[1].set_ylabel("LS power")
    b = ts["bls"]
    if b.get("status") == "COMPUTED":
        ph = ((fr["time"] - b["t0"] + 0.5 * b["period_d"]) % b["period_d"]) - 0.5 * b["period_d"]
        axes[2].plot(ph * 24, fr["flux_detrended"], ".", ms=1, color="#455a64")
        axes[2].set_xlim(-3 * b["duration_h"], 3 * b["duration_h"])
        axes[2].set_xlabel(f"hours from mid-dip (P = {b['period_d']:.5f} d)")
        axes[2].set_ylabel("detrended flux")
    lc = ts["lightcurve"]
    sector = f" sector {lc['sector']}" if lc.get("sector") is not None else ""
    axes[0].set_title(f"{lc.get('target') or ''} {lc.get('observatory')}{sector}", fontsize=9)
    axes[0].set_xlabel(f"time [{lc.get('time_format') or 'd'}]")
    stamp(fig, lc.get("data_kind", "UNVERIFIED"))
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, dpi=120)
    plt.close(fig)
    return path


def spectrum_plot(sp: dict, path: Path) -> Path:
    fr = sp["frame"]
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(fr["x"], fr["flux"], lw=0.6, color="#37474f", label="flux")
    ax.plot(fr["x"], fr["continuum"], lw=1, color="#ef6c00", label="continuum")
    for ln in sp["lines"]:
        if "centre" in ln:
            ax.axvline(ln["centre"], color="#d32f2f" if ln["type"] == "EMISSION" else "#1565c0", lw=0.6, ls=":")
            label = ln["identifications"][0]["line"] + "?" if ln["identifications"] else "unidentified"
            ax.text(ln["centre"], ax.get_ylim()[1], label, rotation=90, fontsize=7, va="top")
    s = sp["spectrum"]
    ax.set_xlabel(f"{s.get('spectral_type') or 'spectral axis'} [{s.get('spectral_unit')}]")
    ax.set_ylabel(f"flux [{s.get('flux_unit')}]")
    ax.legend(fontsize=7)
    stamp(fig, s.get("data_kind", "UNVERIFIED"), "'?' marks a wavelength coincidence, not a confirmed identification")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, dpi=120)
    plt.close(fig)
    return path


def moments_plot(mom: dict, path: Path) -> Path:
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8))
    for ax, key, cmap in zip(axes, ("moment0", "moment1", "moment2"), ("inferno", "RdBu_r", "viridis")):
        im = ax.imshow(mom[key], origin="lower", cmap=cmap, interpolation="nearest")
        fig.colorbar(im, ax=ax, fraction=0.046)
        ax.set_title(key, fontsize=9)
    stamp(fig, mom["cube"].get("data_kind", "UNVERIFIED"), mom["mask_rule"])
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(path, dpi=120)
    plt.close(fig)
    return path
