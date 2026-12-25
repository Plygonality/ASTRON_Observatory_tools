"""Variability and transients in a series of radio images of one field.

The variability measures are those of the LOFAR Transients Pipeline (Swinbank et al. 2015): the coefficient of variation ``V`` and the reduced χ² ``η`` against a constant source.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import RadioImage
from achird_radio.multiwavelength.forced import forced_peak
from achird_radio.source_finding import catalog, gaussfit


@dataclass
class LightCurves:
    ra: np.ndarray
    dec: np.ndarray
    mjd: np.ndarray
    flux: np.ndarray  # (source, epoch), Jy/beam at the source position; NaN outside an image
    err: np.ndarray
    scale: np.ndarray = field(default=None)  # type: ignore[assignment]  # flux-scale factor applied per epoch
    scale_error: np.ndarray = field(default=None)  # type: ignore[assignment]

    def __post_init__(self) -> None:
        if self.scale is None:
            self.scale, self.scale_error = np.ones(len(self.mjd)), np.zeros(len(self.mjd))

    def to_achird(self, i: int):
        """One light curve as a data frame for :mod:`achird.time_domain`."""
        import pandas as pd

        return pd.DataFrame({"time": self.mjd, "flux": self.flux[i], "flux_err": self.err[i]})


def build(images: Sequence[RadioImage], mjd: Sequence[float], ra: Sequence[float], dec: Sequence[float], rms: Sequence[np.ndarray | None] | None = None) -> LightCurves:
    """Measure every position in every image, detected or not, so that light curves have no gaps where a source fades below the detection limit."""
    if len(images) != len(mjd) or len(images) < 2:
        raise InvalidDataError("Give two or more images with one MJD each.")
    beams = {(round(i.require_beam().maj, 2), round(i.require_beam().min, 2), round(i.require_beam().pa, 1)) for i in images}
    if len(beams) > 1 and (max(b[0] * b[1] for b in beams) / min(b[0] * b[1] for b in beams)) > 1.1:
        raise InvalidDataError("The beams of the images differ by more than 10 % in area, so resolved sources would seem to vary. Convolve the images to a common beam first.")
    o = np.argsort(mjd)
    f, e = [], []
    for k in o:
        a, b = forced_peak(images[k], ra, dec, rms[k] if rms else None)
        f.append(a)
        e.append(b)
    return LightCurves(np.asarray(ra, float), np.asarray(dec, float), np.asarray(mjd, float)[o], np.array(f).T, np.array(e).T)


def align_flux_scale(lc: LightCurves, min_snr: float = 20.0, min_sources: int = 5, n_iter: int = 5) -> LightCurves:
    """Remove per-epoch flux-scale differences with the median ratio of bright sources to their own average.

    The correction assumes that most bright sources are constant. The uncertainty of each factor is added to the errors of that epoch. It cannot correct an error that changes across the field.
    """
    f, e = lc.flux.copy(), lc.err.copy()
    with np.errstate(invalid="ignore", divide="ignore"):
        use = np.isfinite(f).all(1) & (np.nanmedian(f / e, 1) > min_snr)
    if use.sum() < min_sources:
        raise InvalidDataError(f"Only {use.sum()} sources are bright enough (S/N > {min_snr}) in all epochs; {min_sources} are needed.")
    g = np.ones(f.shape[1])
    b = f[use]
    for _ in range(n_iter):
        c = b * g
        ref = np.median(c, 1, keepdims=True)
        g /= np.median(c / ref, 0)
        g /= np.exp(np.mean(np.log(g)))
    r = b * g / np.median(b * g, 1, keepdims=True)
    eg = 1.2533 * 1.4826 * np.median(np.abs(r - np.median(r, 0)), 0) / np.sqrt(use.sum())
    return LightCurves(lc.ra, lc.dec, lc.mjd, f * g, np.hypot(e * g, eg * np.abs(f * g)), lc.scale * g, eg)


def variability(lc: LightCurves) -> Table:
    """Variability measures per source.

    ``v`` is the standard deviation divided by the mean, ``eta`` the reduced χ² against the weighted mean, ``p_constant`` the probability of a larger χ² for a constant source, and ``m_debiased`` the modulation index with the noise
    removed (zero when the scatter is below the noise). ``v`` is only meaningful for clear detections.
    """
    from scipy.stats import chi2 as chi2_dist

    f, e = lc.flux, lc.err
    ok = np.isfinite(f) & np.isfinite(e) & (e > 0)
    n = ok.sum(1)
    w = np.where(ok, 1 / np.where(ok, e, 1) ** 2, 0)
    z = np.where(ok, f, 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        wm = (w * z).sum(1) / w.sum(1)
        c2 = (w * (z - wm[:, None]) ** 2).sum(1)
        mean = z.sum(1) / n
        var = np.where(ok, (z - mean[:, None]) ** 2, 0).sum(1) / (n - 1)
        noise = np.where(ok, np.where(ok, e, 0) ** 2, 0).sum(1) / n
        t = Table({"ra": lc.ra, "dec": lc.dec, "n_epoch": n, "mean": mean, "weighted_mean": wm, "v": np.sqrt(var) / mean, "eta": c2 / (n - 1), "p_constant": chi2_dist.sf(c2, n - 1),
                   "m_debiased": np.sqrt(np.maximum(var - noise, 0)) / mean, "max_snr": np.nanmax(np.where(ok, f / np.where(ok, e, 1), np.nan), 1)})
    t["ra"].unit = t["dec"].unit = "deg"
    t["mean"].unit = t["weighted_mean"].unit = "Jy/beam"
    few = n < 2
    for c in ("v", "eta", "p_constant", "m_debiased"):
        t[c][few] = np.nan
    return t


def select_variables(t: Table, false_discovery_rate: float = 0.05, min_v: float = 0.1) -> np.ndarray:
    """Sources that vary, with the false discovery rate controlled over the whole sample (Benjamini & Hochberg 1995).

    ``min_v`` guards against calibration errors, which make bright sources significant at tiny amplitudes. The rate is right only if the flux errors are, so check that the bulk of ``eta`` is near 1.
    """
    from achird_radio.statistics.resample import benjamini_hochberg

    return benjamini_hochberg(np.asarray(t["p_constant"]), false_discovery_rate) & (np.asarray(t["m_debiased"]) > min_v)


def find_transients(images: Sequence[RadioImage], mjd: Sequence[float], reference: Table, threshold: float = 6.0, match_arcsec: float | None = None, finder_config: gaussfit.FinderConfig | None = None) -> Table:
    """Sources in single epochs that are missing from a deeper reference catalogue, with their light curve summarised.

    ``new_vs_reference`` in the metadata says how sensitive the comparison is: a constant source just below the reference limit can pass once by a noise peak, so the epoch flux must exceed that limit by several σ to mean anything.
    The result lists candidates only. Artefacts near bright sources, satellites and aircraft, and scintillation all produce entries.
    """
    if len(images) != len(mjd):
        raise InvalidDataError("Give one MJD per image.")
    cfg = finder_config or gaussfit.FinderConfig(peak_sigma=threshold, max_gauss=2)
    rows = []
    for k, img in enumerate(images):
        tol = match_arcsec or img.require_beam().maj
        found = gaussfit.find_sources(img, cfg)
        if len(found) == 0:
            continue
        if len(reference):
            _, sep, _ = catalog.coords(found).match_to_catalog_sky(catalog.coords(reference))
            found = found[sep.arcsec > tol]
        rows += [(float(r["ra"]), float(r["dec"]), k, float(mjd[k]), float(r["peak_flux"]), float(r["e_peak_flux"]), float(r["peak_flux"] / r["rms"]), int(r["flag"])) for r in found]
    names = ("ra", "dec", "epoch", "mjd", "peak_flux", "e_peak_flux", "snr", "flag")
    if not rows:
        t = Table(names=(*names, "n_epochs_detected", "max_other_snr"), dtype=("f8", "f8", "i8", "f8", "f8", "f8", "f8", "i8", "i8", "f8"))
        return t
    t = Table(rows=rows, names=names)
    t.sort("snr", reverse=True)
    c = catalog.coords(t)
    keep = np.ones(len(t), bool)
    count = np.ones(len(t), int)
    tol = match_arcsec or max(i.require_beam().maj for i in images)
    for i in range(len(t)):
        if keep[i]:
            same = c[i].separation(c).arcsec <= tol
            same[i] = False
            count[i] += int((same & keep).sum())
            keep &= ~same
    t = t[keep]
    t["n_epochs_detected"] = count[keep]
    other = np.full((len(t), len(images)), np.nan)
    for k, img in enumerate(images):
        f, e = forced_peak(img, t["ra"], t["dec"])
        other[:, k] = f / e
    other[np.arange(len(t)), np.asarray(t["epoch"])] = np.nan
    t["max_other_snr"] = [np.nanmax(o) if np.isfinite(o).any() else np.nan for o in other]
    t["ra"].unit = t["dec"].unit = "deg"
    t["peak_flux"].unit = t["e_peak_flux"].unit = "Jy/beam"
    t.meta["status"] = "candidates, not confirmed"
    return t


def structure_function(lc: LightCurves, i: int, n_bins: int = 8) -> Table:
    """First-order structure function of the fractional flux of one source, with the noise term removed. The pairs share epochs, so the bins are correlated."""
    ok = np.isfinite(lc.flux[i]) & np.isfinite(lc.err[i])
    t, f, e = lc.mjd[ok], lc.flux[i][ok], lc.err[i][ok]
    a, b = np.triu_indices(len(t), 1)
    if len(a) < n_bins:
        raise InvalidDataError("Too few epochs for a structure function.")
    lag, d2 = t[b] - t[a], ((f[b] - f[a]) ** 2 - e[a] ** 2 - e[b] ** 2) / np.mean(f) ** 2
    edges = np.geomspace(lag.min(), lag.max() * (1 + 1e-9), n_bins + 1)
    k = np.digitize(lag, edges) - 1
    rows = [(np.exp(np.mean(np.log(lag[k == j]))), d2[k == j].mean(), d2[k == j].std() / np.sqrt((k == j).sum()), int((k == j).sum())) for j in range(n_bins) if (k == j).sum() > 1]
    return Table(rows=rows, names=("lag_day", "sf", "scatter", "n_pairs"))


def surface_density(n_detected: int, area_deg2: float, n_epochs: int, confidence: float = 0.95) -> tuple[float, float, float]:
    """Transient surface density per epoch (deg⁻²): estimate, lower and upper limit from exact Poisson statistics (Gehrels 1986).

    ``area_deg2`` is the area per epoch over which such a transient would have been detected. The first epoch serves as the reference and does not count, so with ``n_epochs`` images there are ``n_epochs − 1`` samples.
    For zero detections the upper limit is one-sided: 3.0/(area × samples) at 95 %.
    """
    from scipy.stats import chi2

    if n_detected < 0 or area_deg2 <= 0 or n_epochs < 2:
        raise InvalidDataError("Need n_detected >= 0, a positive area and at least two epochs.")
    s = area_deg2 * (n_epochs - 1)
    if n_detected == 0:
        return 0.0, 0.0, float(chi2.ppf(confidence, 2) / 2 / s)
    a = 1 - confidence
    return n_detected / s, float(chi2.ppf(a / 2, 2 * n_detected) / 2 / s), float(chi2.ppf(1 - a / 2, 2 * n_detected + 2) / 2 / s)
