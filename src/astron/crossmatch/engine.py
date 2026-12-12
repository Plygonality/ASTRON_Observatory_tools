"""Uncertainty-aware positional cross-matching (network-free core).

For one candidate at (α, δ) with 1σ per-axis positional error σ_src and a
reference source with error σ_cat, the combined per-axis error is

    σ = sqrt(σ_src² + σ_cat² + σ_sys,obs² + σ_sys,cat² [+ σ_pm²])

where σ_sys,obs is the astrometric systematic of the observation's WCS and
σ_sys,cat the catalogue's. An elliptical catalogue error is circularised as
sqrt((a² + b²)/2) (documented approximation). The match radius is
``n_sigma × σ`` (default 3: for a circular 2-D Gaussian the Rayleigh
distribution puts 98.9 % of true counterparts inside), capped at
``max_radius_arcsec``.

Catalogue positions are propagated from the catalogue epoch to the
observation epoch with proper motion when both are known. When the
observation epoch is unknown, positions are not propagated and an extra error
term ``|μ| × 10 yr`` is added (recorded as ``pm_status=EPOCH_UNKNOWN``).

Each (candidate, catalogue) pair gets one status from
:class:`~astron.core.vocabulary.MatchStatus`. ``NO_MATCH`` means only that no
catalogue source lies inside the radius; it is never evidence of novelty
(scientific integrity rules 2-3). The chance-coincidence probability uses the
local source density of the queried field: ``1 − exp(−ρ π r²)``.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from astron.core.vocabulary import MatchStatus
from astron.crossmatch.catalogs import CatalogSpec

ARCSEC = 1.0 / 3600.0


@dataclass
class MatchSettings:
    n_sigma: float = 3.0
    max_radius_arcsec: float = 10.0
    obs_systematic_arcsec: float = 0.1
    default_candidate_err_arcsec: float = 0.1
    unknown_epoch_span_yr: float = 10.0


def _first(df: pd.DataFrame, names) -> str | None:
    for n in names:
        if n in df.columns:
            return n
    return None


def _to_deg(values, is_ra: bool) -> np.ndarray:
    arr = np.asarray(values)
    if arr.dtype.kind in "fiu":
        return arr.astype(float)
    from astropy.coordinates import Angle

    out = np.full(len(arr), np.nan)
    for i, v in enumerate(arr):
        try:
            out[i] = Angle(str(v).strip(), unit="hourangle" if is_ra else "deg").deg
        except Exception:  # noqa: BLE001 - unparseable entries stay NaN
            pass
    return out


def normalise_table(table: Any, spec: CatalogSpec) -> pd.DataFrame:
    """Convert a returned catalogue table to standard columns.

    Output columns: ``ra, dec, err_arcsec, pos_err_source, pmra, pmdec,
    cat_id`` plus ``mag:<name>`` for each available magnitude/flux column.
    """
    df = table.to_pandas() if hasattr(table, "to_pandas") else pd.DataFrame(table)
    if df.empty:
        return pd.DataFrame(columns=["ra", "dec", "err_arcsec", "pos_err_source", "pmra", "pmdec", "cat_id"])
    rc, dc = _first(df, spec.ra_cols), _first(df, spec.dec_cols)
    if rc is None or dc is None:
        raise KeyError(f"{spec.name}: no RA/Dec column among {spec.ra_cols}/{spec.dec_cols}; got {list(df.columns)[:20]}")
    out = pd.DataFrame({"ra": _to_deg(df[rc].to_numpy(), True), "dec": _to_deg(df[dc].to_numpy(), False)})
    scale = 1e-3 if spec.err_unit == "mas" else 1.0
    errs = [df[c].to_numpy(dtype=float) * scale for group in spec.err_cols if (c := _first(df, group))]
    if errs:
        e = np.sqrt(np.mean(np.square(errs), axis=0))
        bad = ~np.isfinite(e) | (e <= 0)
        out["err_arcsec"] = np.where(bad, spec.default_err_arcsec, e)
        out["pos_err_source"] = np.where(bad, "ASSUMED", "CATALOGUE")
    else:
        out["err_arcsec"] = spec.default_err_arcsec
        out["pos_err_source"] = "ASSUMED"
    if spec.pm_cols and all(c in df.columns for c in spec.pm_cols):
        out["pmra"] = pd.to_numeric(df[spec.pm_cols[0]], errors="coerce").to_numpy(float)
        out["pmdec"] = pd.to_numeric(df[spec.pm_cols[1]], errors="coerce").to_numpy(float)
    else:
        out["pmra"] = np.nan
        out["pmdec"] = np.nan
    ic = _first(df, spec.id_cols)
    out["cat_id"] = df[ic].astype(str).str.strip().to_numpy() if ic else [f"{spec.key}:{i}" for i in range(len(df))]
    for m in spec.mag_cols:
        if m in df.columns:
            out[f"mag:{m}"] = pd.to_numeric(df[m], errors="coerce").to_numpy(float)
    for extra in ("otype", "OTYPE", "main_type"):
        if extra in df.columns:
            out["otype"] = df[extra].astype(str).to_numpy()
            break
    return out


def propagate(cat: pd.DataFrame, spec: CatalogSpec, obs_epoch: float | None, settings: MatchSettings):
    """Return (ra, dec, extra_err_arcsec, pm_status) arrays."""
    ra, dec = cat["ra"].to_numpy(float), cat["dec"].to_numpy(float)
    pmra, pmdec = cat["pmra"].to_numpy(float), cat["pmdec"].to_numpy(float)
    has_pm = np.isfinite(pmra) & np.isfinite(pmdec)
    extra = np.zeros(len(cat))
    status = np.where(has_pm, "", "NO_PROPER_MOTION").astype(object)
    if not has_pm.any():
        return ra, dec, extra, status
    if obs_epoch is None or spec.epoch is None:
        total = np.hypot(pmra, pmdec) * 1e-3 * settings.unknown_epoch_span_yr
        extra = np.where(has_pm, total, 0.0)
        status[has_pm] = "EPOCH_UNKNOWN"
        return ra, dec, extra, status
    dt = obs_epoch - spec.epoch
    cosd = np.cos(np.radians(dec))
    ra2 = np.where(has_pm, ra + pmra * dt / 3.6e6 / np.where(cosd > 1e-6, cosd, 1e-6), ra)
    dec2 = np.where(has_pm, dec + pmdec * dt / 3.6e6, dec)
    status[has_pm] = f"PROPAGATED_{spec.epoch:g}_TO_{obs_epoch:.3f}"
    return ra2, dec2, extra, status


def _sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1)))) * 3600.0


def match_candidate(ra: float, dec: float, err_arcsec: float | None, cat: pd.DataFrame, spec: CatalogSpec,
                    obs_epoch: float | None = None, settings: MatchSettings | None = None,
                    field_radius_arcsec: float | None = None) -> tuple[dict, pd.DataFrame]:
    """Match one position against a normalised field table.

    Returns the summary row and a frame of every catalogue source inside the radius.
    """
    settings = settings or MatchSettings()
    row: dict[str, Any] = {"catalog": spec.key, "catalog_name": spec.name, "regime": spec.regime,
                           "citation": spec.citation}
    if not (np.isfinite(ra) and np.isfinite(dec)):
        row.update(status=MatchStatus.NO_COORDINATES.value, coverage="UNKNOWN", n_within=0,
                   note="Candidate has no celestial coordinates (no usable WCS).")
        return row, pd.DataFrame()
    coverage = spec.covers(dec)
    row["coverage"] = coverage
    if coverage == "OUTSIDE_FOOTPRINT":
        row.update(status=MatchStatus.NOT_COVERED.value, n_within=0,
                   note=f"{spec.name} covers Dec {spec.dec_min:+.0f}..{spec.dec_max:+.0f} deg; no statement about this position.")
        return row, pd.DataFrame()
    src_err = err_arcsec if err_arcsec is not None and np.isfinite(err_arcsec) and err_arcsec > 0 else settings.default_candidate_err_arcsec
    row["candidate_err_arcsec"] = src_err
    row["candidate_err_source"] = "MEASURED" if src_err == err_arcsec else "ASSUMED"
    if cat is None or len(cat) == 0:
        row.update(status=MatchStatus.NO_MATCH.value, n_within=0, n_field=0,
                   note="No catalogue source returned for the queried field." +
                   (" Footprint not modelled: this may mean the field is outside the survey." if coverage == "UNKNOWN" else ""))
        return row, pd.DataFrame()
    cra, cdec, pm_err, pm_status = propagate(cat, spec, obs_epoch, settings)
    sep = _sep_arcsec(ra, dec, cra, cdec)
    sigma = np.sqrt(src_err ** 2 + cat["err_arcsec"].to_numpy(float) ** 2 + settings.obs_systematic_arcsec ** 2
                    + spec.systematic_arcsec ** 2 + pm_err ** 2)
    radius = np.minimum(settings.n_sigma * sigma, settings.max_radius_arcsec)
    inside = np.isfinite(sep) & (sep <= radius)
    order = np.argsort(np.where(np.isfinite(sep), sep / sigma, np.inf))
    nearest = int(order[0])
    row["n_field"] = int(np.isfinite(sep).sum())
    row["nearest_sep_arcsec"] = float(sep[nearest])
    row["nearest_norm_sep"] = float(sep[nearest] / sigma[nearest])
    # Local density from the queried field (sources per arcsec^2)
    rho = None
    if field_radius_arcsec and field_radius_arcsec > 0:
        rho = row["n_field"] / (np.pi * field_radius_arcsec ** 2)
        row["field_density_per_arcmin2"] = rho * 3600.0
    n_in = int(inside.sum())
    row["n_within"] = n_in
    within = cat.assign(ra_epoch=cra, dec_epoch=cdec, separation_arcsec=sep, sigma_arcsec=sigma,
                        radius_arcsec=radius, norm_sep=sep / sigma, pm_status=pm_status)[inside]
    within = within.sort_values("norm_sep")
    if n_in == 0:
        row.update(status=MatchStatus.NO_MATCH.value, radius_arcsec=float(radius[nearest]),
                   note="No catalogue source inside the uncertainty-scaled radius. "
                        "This is not evidence that the candidate is new: depth, resolution, wavelength and epoch differ.")
        return row, within
    best = within.iloc[0]
    row.update(
        status=MatchStatus.MATCHED.value if n_in == 1 else MatchStatus.AMBIGUOUS.value,
        match_id=best["cat_id"], match_ra=float(best["ra_epoch"]), match_dec=float(best["dec_epoch"]),
        separation_arcsec=float(best["separation_arcsec"]), norm_sep=float(best["norm_sep"]),
        sigma_arcsec=float(best["sigma_arcsec"]), radius_arcsec=float(best["radius_arcsec"]),
        cat_err_arcsec=float(best["err_arcsec"]), pos_err_source=best["pos_err_source"],
        pm_status=best["pm_status"] or "NO_PROPER_MOTION",
    )
    if n_in > 1:
        row["second_norm_sep"] = float(within.iloc[1]["norm_sep"])
        row["note"] = (f"{n_in} catalogue sources inside the radius; nearest (normalised) reported. "
                       "Resolution or blending differences may make the association ambiguous.")
    else:
        row["note"] = "One catalogue source inside the radius."
    if rho is not None:
        row["p_chance"] = float(1.0 - np.exp(-rho * np.pi * row["radius_arcsec"] ** 2))
    for col in within.columns:
        if col.startswith("mag:") or col == "otype":
            row[col] = best[col]
    return row, within


def crossmatch_frame(candidates: pd.DataFrame, tables: dict[int, Any] | Any, spec: CatalogSpec,
                     obs_epoch: float | None = None, settings: MatchSettings | None = None,
                     field_radius_arcsec: float | None = None, errors: dict[int, str] | None = None
                     ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Match every candidate. ``tables`` is a per-candidate dict of field tables, or one shared table."""
    settings = settings or MatchSettings()
    errors = errors or {}
    rows, counterparts = [], []
    shared = None if isinstance(tables, dict) else normalise_table(tables, spec)
    for idx, cand in candidates.iterrows():
        ra, dec = float(cand.get("ra", np.nan)), float(cand.get("dec", np.nan))
        err = cand.get("pos_err_arcsec")
        err = float(err) if err is not None and pd.notna(err) else None
        if idx in errors:
            r = {"catalog": spec.key, "catalog_name": spec.name, "regime": spec.regime,
                 "status": MatchStatus.QUERY_FAILED.value, "coverage": spec.covers(dec) if np.isfinite(dec) else "UNKNOWN",
                 "n_within": 0, "note": f"Query failed: {errors[idx]}"}
            within = pd.DataFrame()
        else:
            cat = shared if shared is not None else (normalise_table(tables[idx], spec) if idx in tables else None)
            if cat is None:
                r = {"catalog": spec.key, "catalog_name": spec.name, "regime": spec.regime,
                     "status": MatchStatus.NOT_QUERIED.value, "coverage": "UNKNOWN", "n_within": 0,
                     "note": "Not queried."}
                within = pd.DataFrame()
            else:
                r, within = match_candidate(ra, dec, err, cat, spec, obs_epoch, settings, field_radius_arcsec)
        r["candidate_index"] = idx
        if "candidate_id" in cand:
            r["candidate_id"] = cand["candidate_id"]
        r["ra"], r["dec"] = ra, dec
        rows.append(r)
        if len(within):
            counterparts.append(within.assign(candidate_index=idx, catalog=spec.key))
    cp = pd.concat(counterparts, ignore_index=True) if counterparts else pd.DataFrame()
    return pd.DataFrame(rows), cp
