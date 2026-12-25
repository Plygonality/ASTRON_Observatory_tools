"""Identify radio sources with optical or infrared counterparts by the likelihood ratio (Sutherland & Saunders 1992), as done for LoTSS.

``LR = q(m) f(r) / n(m)``: q is the magnitude distribution of true counterparts, f the probability density of the separation, and n the density of background objects. The reliability of a
candidate is ``LR / (Σ LR + 1 − Q0)``, with Q0 the fraction of radio sources that have a counterpart in the image.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.source_finding.catalog import _v, coords


@dataclass
class LRResult:
    candidates: Table  # every pair within the search radius
    best: Table  # one row per radio source; index_b = -1 when no candidate passes
    q0: float
    threshold: float
    completeness: float  # at the threshold
    reliability: float
    random_rate: float = float("nan")  # fraction of random positions that get an identification

    def __str__(self) -> str:
        return f"Q0 = {self.q0:.2f}, threshold {self.threshold:.2f}: completeness {self.completeness:.2f}, reliability {self.reliability:.2f}"


def estimate_q0(sep_nearest: np.ndarray, sep_random: np.ndarray, sigma: float, radii: np.ndarray) -> float:
    """Fraction with a counterpart from the number of blank fields as a function of radius (Fleuren et al. 2012). This is not biased by clustering or by sources with two candidates."""
    real, rand = (np.array([np.mean(s > r) for r in radii]) for s in (sep_nearest, sep_random))
    x = 1 - np.exp(-(radii**2) / (2 * sigma**2))
    ok = rand > 0.05
    if ok.sum() < 3:
        raise InvalidDataError("Every field has a background object at the smallest radii; the catalogue is too dense for this positional error.")
    return float(np.clip(np.sum(x[ok] * (1 - real[ok] / rand[ok])) / np.sum(x[ok] ** 2), 0.01, 0.99))


def identify(radio: Table, optical: Table, mag: str, *, sigma_extra_arcsec: float = 0.3, radius_arcsec: float | None = None, bins: np.ndarray | None = None, seed: int = 0) -> LRResult:
    """Likelihood-ratio identification of the sources in ``radio`` (needs ra, dec, e_ra, e_dec) in ``optical`` (needs ra, dec and a magnitude column).

    ``sigma_extra_arcsec`` is the astrometric error of both catalogues together, added in quadrature to the radio fit errors. The method assumes that the optical position coincides with the radio one. This fails for extended radio galaxies with
    lobes, for which LoTSS relies on visual inspection. Correct a systematic offset first (:func:`achird_radio.multiwavelength.astrometry.offset`).
    """
    if len(radio) < 50:
        raise InvalidDataError("The magnitude distribution of the counterparts needs at least about 50 radio sources.")
    cr, co = coords(radio), coords(optical)
    m = _v(optical, mag)
    good = np.isfinite(m)
    co, m, index = co[good], m[good], np.nonzero(good)[0]
    sr, sd = np.hypot(_v(radio, "e_ra"), sigma_extra_arcsec), np.hypot(_v(radio, "e_dec"), sigma_extra_arcsec)
    typical = float(np.median(np.sqrt(sr * sd)))
    rad = radius_arcsec or min(5 * float(np.percentile(np.maximum(sr, sd), 90)), 15.0)
    # The background density comes from annuli around the radio sources, so it refers to the same area of sky.
    bg_lo, bg_hi = 3 * rad, 8 * rad
    i, j, sep, _ = co.search_around_sky(cr, bg_hi * u.arcsec)
    s = sep.arcsec
    bins = np.histogram_bin_edges(m, bins=np.arange(np.floor(m.min()), np.ceil(m.max()) + 0.5, 0.5)) if bins is None else np.asarray(bins, float)
    area_bg, area_in = len(cr) * np.pi * (bg_hi**2 - bg_lo**2), len(cr) * np.pi * rad**2
    ring = s >= bg_lo
    n_bg = np.histogram(m[j[ring]], bins)[0] / area_bg  # per arcsec² per bin
    inside = s <= rad
    total = np.histogram(m[j[inside]], bins)[0]
    real = np.maximum(total - n_bg * area_in, 0.0)
    # Q0 from blank fields, against random positions in the same area
    rng = np.random.default_rng(seed)
    off = cr.directional_offset_by(rng.uniform(0, 360, len(cr)) * u.deg, rng.uniform(4, 7, len(cr)) * rad * u.arcsec)
    near, rnd = co_match(cr, co), co_match(off, co)
    q0 = estimate_q0(near, rnd, typical, np.linspace(0.5, 4, 15) * typical)
    if real.sum() <= 0:
        raise InvalidDataError("There is no excess of optical objects around the radio sources, so nothing can be identified.")
    real = np.convolve(np.pad(real, 1, mode="edge"), [0.25, 0.5, 0.25], "valid")  # sparse bins are noisy
    q = real / real.sum() * q0
    floor = 0.5 / area_bg
    ii, jj = i[inside], j[inside]

    def ratio(pos: SkyCoord, a: np.ndarray, o: np.ndarray) -> np.ndarray:
        b = np.clip(np.digitize(m[o], bins) - 1, 0, len(n_bg) - 1)
        dra, ddec = (x.arcsec for x in pos[a].spherical_offsets_to(co[o]))
        f = np.exp(-0.5 * ((dra / sr[a]) ** 2 + (ddec / sd[a]) ** 2)) / (2 * np.pi * sr[a] * sd[a])
        return q[b] * f / np.maximum(n_bg[b], floor)

    lr = ratio(cr, ii, jj)
    tot = np.bincount(ii, lr, len(cr))
    rel = lr / (tot[ii] + 1 - q0)
    cand = Table({"index_a": ii, "index_b": index[jj], "sep_arcsec": s[inside], "mag": m[jj], "lr": lr, "reliability": rel})
    cand.sort(["index_a", "lr"])
    # The threshold is where completeness and reliability are equal, or closest to it
    order = np.lexsort((lr, ii))
    last = np.r_[ii[order][1:] != ii[order][:-1], True] if len(ii) else np.empty(0, bool)
    top = order[last]
    lrs, rels = lr[top], rel[top]
    n_true = q0 * len(cr)
    grid = np.unique(np.quantile(lrs[lrs > 0], np.linspace(0, 0.9, 200)))
    comp = np.array([rels[lrs >= t].sum() / n_true for t in grid])
    relia = np.array([rels[lrs >= t].mean() for t in grid])
    k = int(np.argmin(np.abs(comp - relia)))
    out = Table({"index_a": np.arange(len(cr)), "index_b": np.full(len(cr), -1), "sep_arcsec": np.full(len(cr), np.nan), "lr": np.zeros(len(cr)), "reliability": np.zeros(len(cr)), "n_candidates": np.bincount(ii, minlength=len(cr))})
    sel = top[lrs >= grid[k]]
    out["index_b"][ii[sel]], out["sep_arcsec"][ii[sel]] = index[jj[sel]], s[inside][sel]
    out["lr"][ii[top]], out["reliability"][ii[top]] = lrs, rels
    # The same threshold at random positions near the sources, where every identification is false
    hit = np.zeros((10, len(cr)), bool)
    for row in hit:
        away = cr.directional_offset_by(rng.uniform(0, 360, len(cr)) * u.deg, rng.uniform(4, 7, len(cr)) * rad * u.arcsec)
        ra, rb, _, _ = co.search_around_sky(away, rad * u.arcsec)
        row[ra[ratio(away, ra, rb) >= grid[k]]] = True
    return LRResult(cand, out, q0, float(grid[k]), float(min(comp[k], 1.0)), float(relia[k]), float(hit.mean()))


def co_match(a: SkyCoord, b: SkyCoord) -> np.ndarray:
    return a.match_to_catalog_sky(b)[1].arcsec
