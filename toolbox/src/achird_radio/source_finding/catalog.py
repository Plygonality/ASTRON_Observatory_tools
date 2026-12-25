"""Work on source catalogues: quality flags, systematic errors, matching and radio spectra."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from enum import IntFlag
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from achird_radio.core.contracts import SOURCE_SCHEMA
from achird_radio.core.errors import InvalidDataError


class QualityFlag(IntFlag):
    """Bits of the ``flag`` column. RESOLVED and COMPLEX describe the source; the others are warnings."""

    RESOLVED = 1  # larger than the beam by more than 3 sigma
    COMPLEX = 2  # more than one Gaussian in the island
    EDGE = 4  # touches the image edge or blank pixels
    LOW_SNR = 8  # peak below 5 sigma
    BAD_FIT = 16  # not converged, or a reduced chi-squared above 5
    SMALLER_THAN_BEAM = 32  # noise peak or artefact
    NEAR_BRIGHT = 64  # close to a much brighter source, where artefacts are common
    LOW_PB_RESPONSE = 128  # far out in the primary beam


WARNING_FLAGS = QualityFlag.EDGE | QualityFlag.BAD_FIT | QualityFlag.SMALLER_THAN_BEAM | QualityFlag.NEAR_BRIGHT


def _v(t: Table, name: str) -> np.ndarray:
    """Column values as a plain float array; the units are those of the schema."""
    c = t[name]
    return np.asarray(getattr(c, "value", c), float)


def coords(t: Table) -> SkyCoord:
    return SkyCoord(_v(t, "ra"), _v(t, "dec"), unit="deg")


def flag_near_bright(t: Table, radius_arcsec: float, ratio: float = 100.0) -> Table:
    """Flag sources within ``radius_arcsec`` of one that is ``ratio`` times brighter."""
    out = t.copy()
    p, c = _v(t, "peak_flux"), coords(t)
    i, j, _, _ = c.search_around_sky(c, radius_arcsec * u.arcsec) if len(t) > 1 else ([], [], None, None)
    bad = np.zeros(len(t), bool)
    np.logical_or.at(bad, i, p[j] > ratio * p[i])
    base = np.asarray(out["flag"], int) if "flag" in out.colnames else np.zeros(len(t), int)
    out["flag"] = np.where(bad, base | int(QualityFlag.NEAR_BRIGHT), base)
    return out


def with_systematics(t: Table, flux_scale: float = 0.10, astrometry_arcsec: float = 0.2) -> Table:
    """Add ``e_total_flux_all``, ``e_peak_flux_all``, ``e_ra_all`` and ``e_dec_all``: fit errors combined in quadrature with systematics.

    The systematic flux error is shared by all sources in an image. It does not average out, so leave it out when sources of one image are compared
    with each other, and add it once to the mean of a sample. ``flux_scale`` is a fraction; for LoTSS it is about 0.06-0.10.
    """
    out = t.copy()
    for c in ("total_flux", "peak_flux"):
        out[f"e_{c}_all"] = np.hypot(_v(t, f"e_{c}"), flux_scale * _v(t, c))
        out[f"e_{c}_all"].unit = u.Unit(SOURCE_SCHEMA[c].unit)
    for c in ("e_ra", "e_dec"):
        out[f"{c}_all"] = np.hypot(_v(t, c), astrometry_arcsec)
        out[f"{c}_all"].unit = u.arcsec
    out.meta.update(flux_scale_error=flux_scale, astrometry_error_arcsec=astrometry_arcsec)
    return out


def match(a: Table, b: Table, radius_arcsec: float, shift_arcsec: float = 120.0) -> Table:
    """Mutual nearest neighbours within a radius, with an estimate of how many matches are chance.

    The chance rate comes from repeating the match with ``a`` shifted in eight directions. ``meta["expected_false"]`` is the mean number of matches found that way.
    The shift must be larger than the radius and than the size of extended sources.
    """
    if shift_arcsec < 3 * radius_arcsec:
        raise InvalidDataError("shift_arcsec must be at least three times the matching radius.")
    names = ("index_a", "index_b", "sep_arcsec")
    if len(a) == 0 or len(b) == 0:
        t = Table(names=names, dtype=("i8", "i8", "f8"))
        t.meta.update(expected_false=0.0, radius_arcsec=radius_arcsec)
        return t
    ca, cb = coords(a), coords(b)

    def pairs(x: SkyCoord):
        i, s, _ = x.match_to_catalog_sky(cb)
        j, _, _ = cb.match_to_catalog_sky(x)
        k = np.arange(len(x))
        ok = (s.arcsec <= radius_arcsec) & (j[i] == k)
        return k[ok], i[ok], s.arcsec[ok]

    t = Table(pairs(ca), names=names)
    fake = [len(pairs(ca.directional_offset_by(k * 45 * u.deg, shift_arcsec * u.arcsec))[0]) for k in range(8)]
    t.meta.update(expected_false=float(np.mean(fake)), radius_arcsec=radius_arcsec)
    return t


def spectral_index(s1, e1, nu1, s2, e2, nu2) -> tuple[np.ndarray, np.ndarray]:
    """Two-point spectral index with S ∝ ν^α and its 1σ error, from the fractional flux errors.

    Both images need the same resolution and must be sensitive to the same angular scales. Otherwise flux missing at the higher resolution looks like
    a steeper or flatter spectrum. The error is a first-order one: below about 5σ the distribution of α is skewed.
    """
    s1, e1, s2, e2 = (np.asarray(getattr(x, "value", x), float) for x in (s1, e1, s2, e2))
    L = np.log(np.asarray(nu1, float) / np.asarray(nu2, float))
    if np.any(L == 0):
        raise InvalidDataError("The two frequencies are equal.")
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = (s1 > 0) & (s2 > 0)
        a = np.where(ok, np.log(s1 / s2) / L, np.nan)
        return a, np.where(ok, np.hypot(e1 / s1, e2 / s2) / abs(L), np.nan)


def spectral_index_limit(s1, nu1, limit2, nu2):
    """Limit on α when a source is not detected at ``nu2``. A lower limit if ``nu2 < nu1``, an upper limit if ``nu2 > nu1``."""
    return np.log(np.asarray(s1, float) / np.asarray(limit2, float)) / np.log(nu1 / nu2)


def fit_spectra(nu: Sequence[float], s: np.ndarray, e: np.ndarray, curvature: bool = False, nu0: float | None = None) -> Table:
    """Weighted fits of ``ln S = ln S0 + α x + β x²`` with ``x = ln(ν/ν0)``, for every source at once.

    ``s`` and ``e`` have the shape (source, frequency); missing values are NaN and are left out. Values that are not positive cannot enter a logarithmic fit
    and are left out too. ``n_dropped`` counts them, because leaving out faint measurements biases a spectrum. Use :mod:`achird_radio.multiwavelength.sed` for those sources.
    """
    nu, s, e = np.asarray(nu, float), np.atleast_2d(np.asarray(s, float)), np.atleast_2d(np.asarray(e, float))
    k = 3 if curvature else 2
    nu0 = nu0 or float(np.exp(np.mean(np.log(nu))))
    x = np.log(nu / nu0)
    A = np.vstack([x**i for i in range(k)]).T
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = np.isfinite(s) & np.isfinite(e) & (s > 0) & (e > 0)
        w = np.where(ok, (s / e) ** 2, 0.0)
        y = np.where(ok, np.log(np.where(ok, s, 1.0)), 0.0)
    enough = ok.sum(1) >= k
    M = np.einsum("nf,fi,fj->nij", w, A, A)
    M[~enough] = np.eye(k)
    cov = np.linalg.inv(M)
    p = np.einsum("nij,nf,fj,nf->ni", cov, w, A, y)
    chi2 = (w * (y - p @ A.T) ** 2).sum(1)
    nan = np.where(enough, 1.0, np.nan)
    err = np.sqrt(np.einsum("nii->ni", cov))
    t = Table({"s0": np.exp(p[:, 0]) * nan, "e_s0": np.exp(p[:, 0]) * err[:, 0] * nan, "alpha": p[:, 1] * nan, "e_alpha": err[:, 1] * nan})
    if curvature:
        t["beta"], t["e_beta"] = p[:, 2] * nan, err[:, 2] * nan
    t["chi2"], t["dof"], t["n_dropped"] = chi2 * nan, ok.sum(1) - k, (np.isfinite(s) & (s <= 0)).sum(1)
    t.meta["nu0"] = nu0
    return t


def match_frequencies(cats: Sequence[Table], radius_arcsec: float | Sequence[float], reference: int = 0) -> Table:
    """Match catalogues at several frequencies to one of them. One row per reference source, with NaN where there is no match."""
    ref = cats[reference]
    rad = [radius_arcsec] * len(cats) if np.isscalar(radius_arcsec) else list(radius_arcsec)
    n = len(ref)
    s, e, idx = np.full((n, len(cats)), np.nan), np.full((n, len(cats)), np.nan), np.full((n, len(cats)), -1)
    nu, false = [], []
    for k, c in enumerate(cats):
        nu.append(float(np.median(_v(c, "freq"))) * 1e6)
        if k == reference:
            i = j = np.arange(n)
            false.append(0.0)
        else:
            m = match(ref, c, rad[k])
            i, j = np.asarray(m["index_a"]), np.asarray(m["index_b"])
            false.append(m.meta["expected_false"])
        s[i, k], e[i, k], idx[i, k] = _v(c, "total_flux")[j], _v(c, "e_total_flux")[j], j
    t = Table({"source_id": np.asarray(ref["source_id"]).astype(str), "ra": _v(ref, "ra"), "dec": _v(ref, "dec"), "flux": s, "e_flux": e, "index": idx, "n_freq": np.isfinite(s).sum(1)})
    for c, un in (("ra", "deg"), ("dec", "deg"), ("flux", "Jy"), ("e_flux", "Jy")):
        t[c].unit = un
    t.meta.update(freq_hz=nu, expected_false=false)
    return t


def spectral_index_map(img1, img2, min_snr: float = 5.0):
    """Spectral index and error maps from two images. They must already share the pixel grid; they are convolved to a common beam."""
    from achird_radio.core.image import common_beam, convolve_to_beam
    from achird_radio.imaging.mosaic import robust_rms

    if img1.data.shape != img2.data.shape or not np.allclose(img1.wcs.wcs.crval, img2.wcs.wcs.crval) or not np.allclose(img1.wcs.pixel_scale_matrix, img2.wcs.pixel_scale_matrix):
        raise InvalidDataError("The images are on different pixel grids. Regrid one of them first, for example with reproject_interp.")
    b = common_beam([img1.require_beam(), img2.require_beam()])
    i1, i2 = convolve_to_beam(img1, b), convolve_to_beam(img2, b)
    r1, r2 = robust_rms(i1.data), robust_rms(i2.data)
    a, ea = spectral_index(i1.data, r1, i1.require_freq(), i2.data, r2, i2.require_freq())
    with np.errstate(invalid="ignore"):
        bad = ~((i1.data > min_snr * r1) & (i2.data > min_snr * r2))
    a[bad], ea[bad] = np.nan, np.nan
    return i1.replace(data=a, unit="", freq=None), i1.replace(data=ea, unit="", freq=None)


def write_catalog(t: Table, path: str | Path, overwrite: bool = True) -> Path:
    """Write ECSV, FITS or VOTable, chosen by the file name. ECSV keeps all metadata."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fmt = {".ecsv": "ascii.ecsv", ".fits": "fits", ".vot": "votable", ".xml": "votable"}.get(path.suffix.lower())
    if fmt is None:
        raise InvalidDataError(f"Unknown catalogue format {path.suffix!r}; use .ecsv, .fits or .vot.")
    out = Table(t, copy=True)
    if fmt != "ascii.ecsv":
        out.meta = {k: v for k, v in out.meta.items() if isinstance(v, (str, int, float, bool))}
    out.write(path, format=fmt, overwrite=overwrite)
    return path


def read_catalog(path: str | Path, validate: bool = True) -> Table:
    fmt = {".ecsv": "ascii.ecsv", ".fits": "fits", ".vot": "votable", ".xml": "votable"}.get(Path(path).suffix.lower())
    t = Table.read(path, format=fmt)
    return SOURCE_SCHEMA.validate(t) if validate else t


def write_regions(t: Table, path: str | Path, color: str = "cyan") -> Path:
    """DS9 region file with one ellipse per source. CARTA reads it as well."""
    rows = ["# Region file format: DS9 version 4.1", f"global color={color}", "icrs"]
    rows += [f"ellipse({r:.7f},{d:.7f},{a / 2:.3f}\",{b / 2:.3f}\",{p + 90:.2f}) # text={{{n}}}"
             for r, d, a, b, p, n in zip(*(_v(t, c) for c in ("ra", "dec", "maj", "min", "pa")), t["source_id"])]
    Path(path).write_text("\n".join(rows) + "\n", encoding="utf-8")
    return Path(path)


@dataclass
class ResolvedResult:
    resolved: np.ndarray  # bool; False where a value is missing
    log_ratio: np.ndarray  # ln(total/peak)
    threshold: np.ndarray  # ln(total/peak) above which a source counts as resolved
    point_ratio: float  # total/peak of unresolved sources; above 1 when calibration errors blur the image
    e_point_ratio: float


def resolved_sources(t: Table, nsigma: float = 3.0, bright_snr: float = 20.0) -> ResolvedResult:
    """Which sources are larger than the point spread function that the image really has.

    Comparing sizes with the restoring beam fails on real images: phase errors that remain after calibration blur every source, and then nearly all bright sources seem resolved.
    This function takes the locus of unresolved sources from the catalogue. It lies at the mode of ``R = ln(total/peak)`` of bright sources. Noise scatters unresolved sources
    evenly to both sides, but extended sources lie only above, so the width follows from the sources below the locus: ``s² = a² + (b/SNR)²``. A source is resolved when it is more
    than ``nsigma`` such widths above the locus.

    Assumes that unresolved sources are common enough to make the mode, and one amount of blurring in the whole catalogue. Needs 50 sources above ``bright_snr``.
    """
    from scipy.optimize import minimize

    snr = np.asarray(t["peak_flux"], float) / np.asarray(t["rms"], float)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.log(np.asarray(t["total_flux"], float) / np.asarray(t["peak_flux"], float))
    ok = np.isfinite(r) & np.isfinite(snr) & (snr > 0)
    bright = np.sort(r[ok & (snr > bright_snr)])
    if len(bright) < 50:
        raise InvalidDataError(f"Only {len(bright)} sources above {bright_snr:g}σ; at least 50 are needed to find the locus of unresolved sources.")

    def mode(x: np.ndarray) -> float:
        """Middle of the shortest interval that holds a quarter of the values."""
        k = max(10, len(x) // 4)
        i = int(np.argmin(x[k:] - x[:-k]))
        return float(np.median(x[i:i + k + 1]))

    mu = mode(bright)
    rng = np.random.default_rng(0)
    e_mu = float(np.std([mode(np.sort(rng.choice(bright, len(bright)))) for _ in range(100)]))
    low = ok & (r < mu)
    d, w = mu - r[low], 1 / snr[low]

    def loss(p: np.ndarray) -> float:
        s2 = np.exp(2 * p[0]) + (np.exp(p[1]) * w) ** 2
        return float(np.sum(0.5 * np.log(s2) + d**2 / (2 * s2)))

    a, b = np.exp(minimize(loss, [np.log(0.05), 0.0], method="Nelder-Mead").x)
    with np.errstate(divide="ignore", invalid="ignore"):
        lim = mu + nsigma * np.sqrt(a**2 + (b / snr) ** 2)
    return ResolvedResult(ok & (r > lim), r, lim, float(np.exp(mu)), float(np.exp(mu) * e_mu))
