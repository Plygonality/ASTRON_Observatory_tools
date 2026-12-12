"""Multi-wavelength and multi-epoch comparison of image observations.

Three operations:

``region_summary``
    Cutouts of one sky position in several observations, each with its
    wavelength, resolution, pixel scale, depth and whether the position is
    covered at all. Cutouts are never resampled for display.

``forced_photometry`` / ``associate``
    For every source detected in any band, measure aperture flux at the same
    sky position in every other band. Where the flux is below
    ``n_sigma_limit`` × its uncertainty, an **upper limit** is reported
    instead of a measurement. A non-detection in a shallower or lower-resolution
    image is not evidence of absence; each row records the depth that applies.

``compare_epochs``
    Two observations of the same field in the same band: sources are matched
    on the sky; for each one forced photometry in both epochs gives a flux
    change and its significance. Classes are ``NEW_IN_EPOCH2``,
    ``ABSENT_IN_EPOCH2``, ``VARIABLE``, ``STABLE``, ``NOT_COVERED_IN_OTHER``.
    They are *photometric* labels on a 2-epoch comparison, not astrophysical
    classifications (a "new" source may be a moving object, a cosmic ray or a
    PSF difference). Different bands or instruments are refused unless
    ``allow_mixed=True`` (then labels carry ``CROSS_INSTRUMENT``).

Depth: the 5σ point-source limit in the image unit is
``5 × RMS × sqrt(4π σ_psf²)`` (optimal PSF-weighted noise-equivalent area).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from astron.core.errors import InvalidDataError
from astron.models.observation import Observation

GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))


def point_source_limit(rms: float, fwhm_px: float | None, n_sigma: float = 5.0) -> float | None:
    if not fwhm_px or not np.isfinite(rms):
        return None
    nea = 4 * np.pi * (fwhm_px / GAUSS_FWHM) ** 2
    return float(n_sigma * rms * np.sqrt(nea))


def _robust_rms(obs: Observation) -> float:
    d = np.asarray(obs.science, float)
    d = d[np.isfinite(d)]
    if d.size == 0:
        return float("nan")
    med = np.median(d)
    return float(1.4826 * np.median(np.abs(d - med)))


@dataclass
class BandInfo:
    label: str
    observation: Observation
    rms: float
    fwhm_px: float | None
    image: np.ndarray | None = None  # background-subtracted image, when available

    @classmethod
    def from_result(cls, result, label: str | None = None) -> BandInfo:
        obs = result.observation
        return cls(label or _label(obs), obs, result.background.median_rms,
                   result.run_record.get("psf_fwhm_px_used"), result.image)

    @classmethod
    def from_observation(cls, obs: Observation, label: str | None = None) -> BandInfo:
        return cls(label or _label(obs), obs, _robust_rms(obs), obs.resolution_fwhm_px(), None)

    def describe(self) -> dict[str, Any]:
        o = self.observation
        return {"band": self.label, "observatory": o.observatory, "instrument": o.instrument,
                "filter": o.filter_name, "wavelength_um": o.wavelength_um.value if o.wavelength_um.known else None,
                "pixel_scale_arcsec": o.pixel_scale_or_none(), "fwhm_px": self.fwhm_px,
                "fwhm_arcsec": (self.fwhm_px * o.pixel_scale_or_none()) if self.fwhm_px and o.pixel_scale_or_none() else None,
                "unit": o.unit, "data_kind": o.data_kind.value,
                "limit_5sigma_point": point_source_limit(self.rms, self.fwhm_px)}


def _label(obs: Observation) -> str:
    return "/".join(str(p) for p in (obs.observatory, obs.instrument, obs.filter_name) if p) or obs.provenance.filename


def region_summary(bands: list[BandInfo], ra: float, dec: float, size_arcsec: float = 10.0) -> list[dict[str, Any]]:
    from astropy.nddata import Cutout2D

    out = []
    for b in bands:
        o = b.observation
        info = b.describe()
        if not o.has_celestial_wcs or not o.contains(ra, dec):
            info.update(covered=False, cutout=None)
            out.append(info)
            continue
        x, y = o.world_to_pixel(ra, dec)
        scale = o.pixel_scale_or_none() or 0.1
        npx = max(5, int(round(size_arcsec / scale)))
        data = b.image if b.image is not None else o.science
        cut = Cutout2D(np.asarray(data), (float(x[0]), float(y[0])), (npx, npx), mode="partial", fill_value=np.nan)
        info.update(covered=True, x=float(x[0]), y=float(y[0]), cutout=cut.data, cutout_size_px=npx)
        out.append(info)
    return out


def forced_photometry(band: BandInfo, ra: np.ndarray, dec: np.ndarray, radius_arcsec: float | None = None,
                      n_sigma_limit: float = 3.0) -> pd.DataFrame:
    """Aperture flux at sky positions; upper limits where not significant."""
    from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry

    o = band.observation
    ra, dec = np.atleast_1d(ra).astype(float), np.atleast_1d(dec).astype(float)
    rows = pd.DataFrame({"ra": ra, "dec": dec, "band": band.label})
    if not o.has_celestial_wcs:
        rows["status"] = "NO_WCS"
        return rows
    x, y = o.world_to_pixel(ra, dec)
    scale = o.pixel_scale_or_none()
    r = (radius_arcsec / scale) if (radius_arcsec and scale) else max(1.5, band.fwhm_px or 2.0)
    data = np.array(band.image if band.image is not None else o.science, dtype=float)
    finite = np.isfinite(data)
    ny, nx = data.shape
    inside = (x >= r) & (x < nx - r) & (y >= r) & (y < ny - r)
    rows["x"], rows["y"], rows["aper_radius_px"] = x, y, r
    flux = np.full(len(ra), np.nan)
    err = np.full(len(ra), np.nan)
    if inside.any():
        pos = np.c_[x[inside], y[inside]]
        ap = CircularAperture(pos, r)
        ann = CircularAnnulus(pos, 4 * r, 6 * r)
        work = np.where(finite, data, 0.0)
        phot = aperture_photometry(work, ap, mask=~finite)
        bkg = []
        for m in ann.to_mask(method="center"):
            vals = m.get_values(data)
            vals = vals[np.isfinite(vals)]
            bkg.append(np.median(vals) if vals.size > 5 else 0.0)
        bkg = np.asarray(bkg)
        flux[inside] = np.asarray(phot["aperture_sum"], float) - bkg * ap.area
        sd = o.stddev()
        if sd is not None:
            var = np.where(np.isfinite(sd), sd ** 2, 0.0)
            err[inside] = np.sqrt(np.asarray(aperture_photometry(var, ap)["aperture_sum"], float))
        else:
            err[inside] = band.rms * np.sqrt(ap.area)
    on_finite = np.zeros(len(ra), bool)
    for i in np.flatnonzero(inside):
        on_finite[i] = finite[int(round(y[i])), int(round(x[i]))]
    rows["flux"], rows["flux_err"] = flux, err
    sig = flux / err
    rows["significance"] = sig
    rows["status"] = np.select(
        [~inside | ~on_finite, sig >= n_sigma_limit],
        ["NOT_COVERED", "MEASURED"], "UPPER_LIMIT")
    rows["upper_limit"] = np.where(rows["status"] == "UPPER_LIMIT", np.maximum(flux, 0) + n_sigma_limit * err, np.nan)
    rows["unit"] = o.unit
    return rows


def associate(results: list, labels: list[str] | None = None, radius_arcsec: float | None = None,
              n_sigma_limit: float = 3.0) -> pd.DataFrame:
    """Merge detections from several bands; forced photometry in every band."""
    bands = [BandInfo.from_result(r, (labels or [None] * len(results))[i]) for i, r in enumerate(results)]
    positions = []
    for b, r in zip(bands, results):
        c = r.catalog
        if len(c) and "ra" in c:
            positions.append(pd.DataFrame({"ra": c["ra"], "dec": c["dec"], "detected_in": b.label}).dropna())
    if not positions:
        raise InvalidDataError("No detections with celestial coordinates to associate.")
    allpos = pd.concat(positions, ignore_index=True)
    # merge positions closer than the largest resolution element among bands
    res = [b.describe()["fwhm_arcsec"] for b in bands]
    link = radius_arcsec or max([v for v in res if v] or [1.0])
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    coords = SkyCoord(allpos["ra"].to_numpy() * u.deg, allpos["dec"].to_numpy() * u.deg)
    group = -np.ones(len(allpos), int)
    gid = 0
    idx1, idx2, _, _ = coords.search_around_sky(coords, link * u.arcsec)
    neighbours: dict[int, list[int]] = {}
    for a, b2 in zip(idx1, idx2):
        neighbours.setdefault(int(a), []).append(int(b2))
    for i in range(len(allpos)):
        if group[i] >= 0:
            continue
        stack = [i]
        while stack:
            k = stack.pop()
            if group[k] >= 0:
                continue
            group[k] = gid
            stack.extend(j for j in neighbours.get(k, []) if group[j] < 0)
        gid += 1
    allpos["group"] = group
    merged = allpos.groupby("group").agg(ra=("ra", "mean"), dec=("dec", "mean"),
                                         detected_in=("detected_in", lambda s: ",".join(sorted(set(s)))),
                                         n_members=("ra", "size")).reset_index()
    for b in bands:
        fp = forced_photometry(b, merged["ra"].to_numpy(), merged["dec"].to_numpy(), n_sigma_limit=n_sigma_limit)
        for col in ("flux", "flux_err", "status", "upper_limit"):
            merged[f"{b.label}:{col}"] = fp[col].to_numpy()
    merged["link_radius_arcsec"] = link
    merged.attrs["bands"] = [b.describe() for b in bands]
    merged.attrs["note"] = ("Upper limits are 3σ at the position in that band's depth and resolution. A source "
                            "seen in only one band is not thereby unusual: depth and wavelength differ.")
    return merged


def compare_epochs(result1, result2, *, n_sigma: float = 5.0, match_radius_arcsec: float | None = None,
                   allow_mixed: bool = False) -> pd.DataFrame:
    """Two-epoch comparison with forced photometry in both epochs."""
    o1, o2 = result1.observation, result2.observation
    same = (o1.observatory, o1.instrument, o1.filter_name) == (o2.observatory, o2.instrument, o2.filter_name)
    if not same and not allow_mixed:
        raise InvalidDataError("Epochs differ in observatory/instrument/filter "
                               f"({_label(o1)} vs {_label(o2)}); pass allow_mixed=True to compare anyway.")
    if o1.unit != o2.unit:
        raise InvalidDataError(f"Image units differ ({o1.unit} vs {o2.unit}); calibrate to a common unit first.")
    b1, b2 = BandInfo.from_result(result1, "epoch1"), BandInfo.from_result(result2, "epoch2")
    pos = pd.concat([result1.catalog[["ra", "dec"]].assign(origin="epoch1"),
                     result2.catalog[["ra", "dec"]].assign(origin="epoch2")], ignore_index=True).dropna()
    scale = o1.pixel_scale_or_none() or 0.1
    link = match_radius_arcsec or max(1.0, (b1.fwhm_px or 2.0)) * scale
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    c = SkyCoord(pos["ra"].to_numpy() * u.deg, pos["dec"].to_numpy() * u.deg)
    keep = np.ones(len(pos), bool)
    e1 = (pos["origin"] == "epoch1").to_numpy()
    if e1.any() and (~e1).any():
        _, sep, _ = c[~e1].match_to_catalog_sky(c[e1])
        dup = np.flatnonzero(~e1)[sep.arcsec < link]
        keep[dup] = False
    src = pos[keep].reset_index(drop=True)
    f1 = forced_photometry(b1, src["ra"].to_numpy(), src["dec"].to_numpy())
    f2 = forced_photometry(b2, src["ra"].to_numpy(), src["dec"].to_numpy())
    out = src.copy()
    for tag, f in (("1", f1), ("2", f2)):
        out[f"flux{tag}"], out[f"flux_err{tag}"], out[f"status{tag}"] = f["flux"], f["flux_err"], f["status"]
    diff = out["flux2"] - out["flux1"]
    derr = np.hypot(out["flux_err1"], out["flux_err2"])
    out["delta_flux"], out["delta_sigma"] = diff, diff / derr
    out["ratio"] = out["flux2"] / out["flux1"]
    covered = (out["status1"] != "NOT_COVERED") & (out["status2"] != "NOT_COVERED")
    sig1 = out["flux1"] / out["flux_err1"]
    sig2 = out["flux2"] / out["flux_err2"]
    out["change_class"] = np.select(
        [~covered,
         (sig1 < 3) & (sig2 >= n_sigma) & (out["delta_sigma"] >= n_sigma),
         (sig2 < 3) & (sig1 >= n_sigma) & (out["delta_sigma"] <= -n_sigma),
         out["delta_sigma"].abs() >= n_sigma],
        ["NOT_COVERED_IN_OTHER", "NEW_IN_EPOCH2", "ABSENT_IN_EPOCH2", "VARIABLE"], "STABLE")
    if not same:
        out["change_class"] = out["change_class"] + ":CROSS_INSTRUMENT"
    out.attrs["note"] = ("Two-epoch photometric labels at the stated significance. Systematics (PSF change, "
                         "astrometric offset, calibration drift, cosmic rays) are not removed; inspect every case.")
    out.attrs["dates"] = [o1.observation_date, o2.observation_date]
    return out.sort_values("delta_sigma", key=np.abs, ascending=False).reset_index(drop=True)


def difference_image(obs1: Observation, obs2: Observation, scale: float = 1.0) -> tuple[np.ndarray, dict[str, Any]]:
    """``obs2 − scale × obs1`` on obs2's grid (reprojected with ``reproject`` if grids differ).

    No PSF matching is performed; residuals around bright sources are expected.
    """
    info: dict[str, Any] = {"psf_matched": False, "scale": scale}
    if obs1.shape == obs2.shape and obs1.has_celestial_wcs and obs2.has_celestial_wcs:
        x, y = obs1.world_to_pixel(*obs2.pixel_to_world([0, obs2.shape[1] - 1], [0, obs2.shape[0] - 1]))
        if np.allclose([x[0], y[0], x[1], y[1]], [0, 0, obs2.shape[1] - 1, obs2.shape[0] - 1], atol=0.05):
            info["resampled"] = False
            return np.asarray(obs2.science, float) - scale * np.asarray(obs1.science, float), info
    try:
        from reproject import reproject_interp
    except ImportError as exc:
        from astron.core.errors import OptionalDependencyError

        raise OptionalDependencyError("reproject", "align", "resampling one epoch onto another") from exc
    arr, _ = reproject_interp((np.asarray(obs1.science, float), obs1.wcs), obs2.wcs, shape_out=obs2.shape)
    info["resampled"] = True
    info["method"] = "reproject_interp (bilinear); flux per pixel assumed (surface-brightness units preserve, counts do not)"
    return np.asarray(obs2.science, float) - scale * arr, info
