"""Completeness, flux bias and false detections, measured by injecting artificial sources."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from achird.validation.statistics import wilson_interval
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import RadioImage
from achird_radio.core.parallel import pmap
from achird_radio.source_finding.catalog import coords
from achird_radio.source_finding.gaussfit import FinderConfig, find_sources, model_image


@dataclass
class CompletenessResult:
    bins: Table  # one row per flux bin
    injected: Table  # one row per injected source

    def level(self, fraction: float = 0.95) -> float:
        """Flux density (Jy) above which every bin is at least this complete; NaN if never reached."""
        c, s = np.asarray(self.bins["completeness"]), np.asarray(self.bins["flux"])
        below = np.nonzero(~(c >= fraction))[0]
        if len(below) == 0:
            return float(s[0])
        k = below[-1]
        if k == len(c) - 1:
            return float("nan")
        return float(np.exp(np.interp(fraction, [c[k], c[k + 1]], np.log([s[k], s[k + 1]]))))


def measure(img: RadioImage, flux_range: tuple[float, float], n_bins: int = 10, n_per_bin: int = 100, per_image: int = 50, sources: Table | None = None,
            finder: Callable[[RadioImage], Table] | None = None, response: np.ndarray | None = None, seed: int = 0, match_arcsec: float | None = None, workers: int | None = None) -> CompletenessResult:
    """Inject point sources into an image, run the finder, and count what comes back.

    ``sources`` is the catalogue of the image; those sources stay in the image, and injected ones that land on a brighter one are lost, as they are in reality.
    A recovered source must lie within ``match_arcsec`` (half a beam by default) and must not be a source that was there before. ``response`` is the primary beam:
    injected fluxes are true fluxes, and the image must be primary-beam corrected. The result describes point sources only. Resolved sources are detected by
    their peak, so their completeness is lower at the same total flux.
    """
    lo, hi = flux_range
    if not 0 < lo < hi:
        raise InvalidDataError("flux_range needs 0 < low < high.")
    find = finder or (lambda im: find_sources(im, FinderConfig(max_gauss=3)))
    beam = img.require_beam()
    tol = match_arcsec or beam.maj / 2
    base = sources if sources is not None else find(img)
    rng = np.random.default_rng(seed)
    edges = np.geomspace(lo, hi, n_bins + 1)
    flux = np.concatenate([np.exp(rng.uniform(np.log(a), np.log(b), n_per_bin)) for a, b in zip(edges[:-1], edges[1:])])
    flux = rng.permutation(flux)
    ny, nx = img.data.shape
    margin = int(np.ceil(beam.maj / np.sqrt(img.pixel_area)))
    good = np.isfinite(img.data)
    if response is not None:
        good &= np.isfinite(response) & (response > 0)
    jobs = []
    for part in np.array_split(flux, max(1, int(np.ceil(len(flux) / per_image)))):
        xy: list[np.ndarray] = []
        for _ in range(200 * len(part)):
            q = np.array([rng.uniform(margin, nx - 1 - margin), rng.uniform(margin, ny - 1 - margin)])
            if good[int(round(q[1])), int(round(q[0]))] and all(np.hypot(*(q - o)) > 4 * margin for o in xy):
                xy.append(q)
                if len(xy) == len(part):
                    break
        else:
            raise InvalidDataError("The image is too small for this many sources at once; lower per_image.")
        ra, dec = img.wcs.pixel_to_world_values(*np.array(xy).T)
        cat = Table({"ra": ra, "dec": dec, "peak_flux": part, "maj": np.full(len(part), beam.maj), "min": np.full(len(part), beam.min), "pa": np.full(len(part), beam.pa)})
        jobs.append((part, ra, dec, cat))

    def search(job) -> Table:
        return find(img.replace(data=np.asarray(img.data, float) + model_image(job[3], img)))

    rows = []
    for (part, ra, dec, _), got in zip(jobs, pmap(search, jobs, "processes" if len(jobs) > 1 and workers != 1 else "serial", workers)):
        inj = SkyCoord(ra, dec, unit="deg")
        rec = np.full((len(part), 2), np.nan)
        if len(got):
            i, sep, _ = inj.match_to_catalog_sky(coords(got))
            ok = sep.arcsec <= tol
            if len(base):  # an existing brighter source at that place does not count as a recovery
                j, s2, _ = inj.match_to_catalog_sky(coords(base))
                old = np.asarray(getattr(base["total_flux"], "value", base["total_flux"]), float)[j]
                ok &= ~((s2.arcsec <= tol) & (old > part))
            f = [np.asarray(getattr(got[c], "value", got[c]), float) for c in ("total_flux", "peak_flux")]
            rec[ok, 0], rec[ok, 1] = f[0][i[ok]], f[1][i[ok]]
        rows += [(r, d, s, a, b) for r, d, s, (a, b) in zip(ra, dec, part, rec)]
    t = Table(rows=rows, names=("ra", "dec", "flux", "rec_total", "rec_peak"))
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        k = (t["flux"] >= a) & (t["flux"] < b) if b < edges[-1] else (t["flux"] >= a)
        r = np.asarray(t["rec_total"][k])
        d = np.isfinite(r)
        lo_ci, hi_ci = wilson_interval(int(d.sum()), int(k.sum()))
        ratio = r[d] / np.asarray(t["flux"][k])[d]
        out.append((np.sqrt(a * b), a, b, int(k.sum()), int(d.sum()), d.mean(), min(lo_ci, d.mean()), max(hi_ci, d.mean()), np.median(ratio) if d.any() else np.nan))
    names = ("flux", "flux_lo", "flux_hi", "n", "n_found", "completeness", "ci_lo", "ci_hi", "median_flux_ratio")
    bins = Table(rows=out, names=names)
    for c in ("flux", "flux_lo", "flux_hi"):
        bins[c].unit = u.Jy
    bins.meta["interval"] = "95 % Wilson"
    return CompletenessResult(bins, t)


def false_detections(img: RadioImage, finder: Callable[[RadioImage], Table] | None = None) -> dict[str, float]:
    """Detections in the negated image, as an estimate of the number of false ones. Valid when the noise is symmetric; negative bowls around bright sources add to it."""
    find = finder or (lambda im: find_sources(im))
    n, p = len(find(img.replace(data=-np.asarray(img.data, float)))), len(find(img))
    return {"negative": n, "positive": p, "reliability": float(1 - n / p) if p else float("nan")}
