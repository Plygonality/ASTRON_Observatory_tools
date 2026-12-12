"""Evidence-based candidate inspection (artefact screening).

Extracted and generalised from RomanArtifactLens (Plygonality, MIT). Each
check yields an ``Evidence`` item with a stable code, a severity, the measured
value, and the threshold. The overall review status is a *triage* aid:

* ``REVIEW_RECOMMENDED`` with ``artefact_evidence="STRONG"`` — e.g. an
  EXCLUSION DQ bit at the candidate centre, flat-topped saturated core,
  non-finite core.
* ``REVIEW_RECOMMENDED`` with ``artefact_evidence="MODERATE"`` — sharper than
  the PSF, DQ in aperture, edge proximity, noisy background, etc.
* ``NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS`` — no check fired. This is **not**
  evidence that the candidate is astrophysical.
* ``INSUFFICIENT_EVIDENCE`` — the position cannot be inspected.

DETECTOR_REFERENCE, GEOMETRIC and INFORMATIONAL DQ bits are reported as
context and do not count as artefact evidence on their own (ArtifactLens
finding C-05); a reference flag exactly at the centre of a source that is also
sharper than the PSF does (e.g. a documented hot pixel).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np

from astron.core import dq as dqmod
from astron.core.vocabulary import ReviewStatus
from astron.models.observation import Observation

STRONG, MODERATE, INFO = "STRONG", "MODERATE", "INFO"
GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))


@dataclass
class Evidence:
    code: str
    severity: str
    message: str
    value: Any = None
    threshold: Any = None


@dataclass
class InspectionResult:
    x: float
    y: float
    status: ReviewStatus
    artefact_evidence: str = "NONE"
    evidence: list[Evidence] = field(default_factory=list)
    measurements: dict[str, Any] = field(default_factory=dict)

    @property
    def codes(self) -> list[str]:
        return [e.code for e in self.evidence if e.severity != INFO]

    def to_dict(self) -> dict[str, Any]:
        return {"x": self.x, "y": self.y, "status": self.status.value, "artefact_evidence": self.artefact_evidence,
                "evidence": [asdict(e) for e in self.evidence], "measurements": self.measurements,
                "note": "Triage of instrumental-artefact indicators only; not an astrophysical classification."}


def _cut(a, x, y, r):
    ny, nx = a.shape
    xi, yi = int(round(x)), int(round(y))
    y0, y1, x0, x1 = max(0, yi - r), min(ny, yi + r + 1), max(0, xi - r), min(nx, xi + r + 1)
    return a[y0:y1, x0:x1], (x0, y0)


def _gauss_fit(stamp, fwhm):
    """Fit amplitude+offset of a fixed-width Gaussian at the stamp peak; return residual fraction."""
    finite = np.isfinite(stamp)
    if finite.sum() < 9:
        return None
    yy, xx = np.indices(stamp.shape)
    py, px = np.unravel_index(np.nanargmax(np.where(finite, stamp, -np.inf)), stamp.shape)
    s = fwhm / GAUSS_FWHM
    g = np.exp(-((xx - px) ** 2 + (yy - py) ** 2) / (2 * s * s))
    A = np.c_[g[finite], np.ones(finite.sum())]
    coef, *_ = np.linalg.lstsq(A, stamp[finite], rcond=None)
    model = A @ coef
    resid = stamp[finite] - model
    signal = np.sum(np.abs(model - coef[1]))
    return float(np.sum(np.abs(resid)) / signal) if signal > 0 else None


def inspect_position(obs: Observation, x: float, y: float, image: np.ndarray | None = None,
                     psf_fwhm_px: float | None = None, rms: float | None = None,
                     row: dict | None = None) -> InspectionResult:
    sci = obs.science if image is None else image
    ev: list[Evidence] = []
    meas: dict[str, Any] = {}
    fwhm = psf_fwhm_px or obs.resolution_fwhm_px() or 2.5
    r_ap = max(2, int(np.ceil(fwhm)))
    ny, nx = sci.shape
    xi, yi = int(round(x)), int(round(y))
    if not (0 <= xi < nx and 0 <= yi < ny):
        return InspectionResult(x, y, ReviewStatus.INSUFFICIENT_EVIDENCE, "UNKNOWN",
                                [Evidence("AST-OUTSIDE", STRONG, "Position outside the image.")])

    # --- data quality -----------------------------------------------------
    if obs.dq is None:
        ev.append(Evidence("AST-DQ-ABSENT", INFO, "No data-quality plane; DQ checks not possible."))
    else:
        centre = int(obs.dq[yi, xi])
        ap, _ = _cut(obs.dq, x, y, r_ap)
        ap_bits = int(np.bitwise_or.reduce(ap.ravel().astype(np.int64))) if ap.size else 0
        d = obs.dq_dictionary
        meas["dq_centre"] = centre
        meas["dq_aperture_or"] = ap_bits
        if d is None:
            if centre:
                ev.append(Evidence("AST-DQ-CENTRE-UNDOCUMENTED", MODERATE,
                                   "Non-zero DQ at centre; no dictionary to interpret it.", centre))
        else:
            dc = d.decompose(centre)
            names_c = dc["named"]
            if dc["unknown_bit_values"]:
                ev.append(Evidence("AST-DQ-CENTRE-UNDOCUMENTED", MODERATE,
                                   f"Undocumented DQ bit(s) at centre: {dc['unknown_bit_values']}.", centre))
            meas["dq_centre_flags"] = names_c
            cats_c = {d.category_of(n) for n in names_c}
            if dqmod.EXCLUSION in cats_c:
                ev.append(Evidence("AST-DQ-CENTRE-EXCLUSION", STRONG,
                                   f"Exclusion-class DQ flag(s) at centre: {', '.join(names_c)}.", centre))
            elif dqmod.EXPOSURE_CONDITION in cats_c or dqmod.RELIABILITY in cats_c:
                ev.append(Evidence("AST-DQ-CENTRE-CONDITION", MODERATE,
                                   f"Condition/reliability DQ flag(s) at centre: {', '.join(names_c)}.", centre))
            names_a = [n for n in d.decompose(ap_bits)["named"] if n not in names_c]
            cats_a = {n: d.category_of(n) for n in names_a}
            sig = [n for n, c in cats_a.items() if c in (dqmod.EXCLUSION, dqmod.EXPOSURE_CONDITION, dqmod.RELIABILITY)]
            if sig:
                ev.append(Evidence("AST-DQ-APERTURE", MODERATE, f"DQ flag(s) inside the aperture: {', '.join(sig)}.", ap_bits))
            ref = [n for n, c in {**cats_a, **{n: d.category_of(n) for n in names_c}}.items()
                   if c in (dqmod.DETECTOR_REFERENCE, dqmod.INFORMATIONAL, dqmod.GEOMETRIC)]
            if ref:
                ev.append(Evidence("AST-DQ-REFERENCE-ONLY", INFO,
                                   f"Reference/informational flags present (not artefact evidence): {', '.join(ref)}."))

    # --- pixel values -----------------------------------------------------
    stamp, _ = _cut(np.asarray(sci, float), x, y, r_ap)
    nonfinite = int((~np.isfinite(stamp)).sum())
    meas["nonfinite_in_aperture"] = nonfinite
    if nonfinite:
        core, _ = _cut(np.asarray(sci, float), x, y, 1)
        sev = STRONG if (~np.isfinite(core)).any() else MODERATE
        ev.append(Evidence("AST-NONFINITE", sev, f"{nonfinite} non-finite pixel(s) near the candidate.", nonfinite))
    margin = min(xi, yi, nx - 1 - xi, ny - 1 - yi)
    meas["edge_distance_px"] = margin
    if margin < 3 * fwhm:
        ev.append(Evidence("AST-EDGE", MODERATE, "Within 3 PSF FWHM of the image edge.", margin, 3 * fwhm))

    # --- uncertainty plane --------------------------------------------------
    sd = obs.stddev()
    if sd is not None:
        su, _ = _cut(sd, x, y, r_ap)
        bad = ~np.isfinite(su) | (su <= 0)
        meas["uncertainty_bad_pixels"] = int(bad.sum())
        if bad.any():
            ev.append(Evidence("AST-UNCERTAINTY", MODERATE, "Invalid (non-finite or non-positive) uncertainty in aperture.", int(bad.sum())))
        else:
            local = float(np.nanmedian(su))
            glob = float(np.nanmedian(sd))
            meas["uncertainty_local_over_global"] = local / glob if glob > 0 else None
            if glob > 0 and local / glob > 3:
                ev.append(Evidence("AST-UNCERTAINTY-HIGH", MODERATE, "Local uncertainty > 3× image median.", local / glob, 3))

    # --- local background -------------------------------------------------
    ring, _ = _cut(np.asarray(sci, float), x, y, 6 * r_ap)
    yy, xx = np.indices(ring.shape)
    cy, cx = (ring.shape[0] - 1) / 2, (ring.shape[1] - 1) / 2
    rr = np.hypot(xx - cx, yy - cy)
    ann = ring[(rr > 3 * r_ap) & (rr <= 6 * r_ap) & np.isfinite(ring)]
    if ann.size > 20 and rms:
        bkg_med = float(np.median(ann))
        bkg_std = float(1.4826 * np.median(np.abs(ann - bkg_med)))
        meas["local_background"] = bkg_med
        meas["local_background_scatter_over_rms"] = bkg_std / rms
        if bkg_std / rms > 2:
            ev.append(Evidence("AST-BACKGROUND", MODERATE, "Local background scatter > 2× global RMS (crowding, halo or structure).", bkg_std / rms, 2))

    # --- morphology vs PSF ------------------------------------------------
    if row is not None:
        pf = row.get("peak_fraction_over_psf")
        fr = row.get("fwhm_over_psf")
        meas.update(peak_fraction_over_psf=pf, fwhm_over_psf=fr)
        if pf is not None and np.isfinite(pf) and pf > 2:
            ev.append(Evidence("AST-SHARPER-THAN-PSF", MODERATE,
                               "Peak pixel holds > 2× the flux fraction a PSF would: cosmic ray / hot pixel signature.", pf, 2))
        elif fr is not None and np.isfinite(fr) and fr < 0.6:
            ev.append(Evidence("AST-SHARPER-THAN-PSF", MODERATE, "Profile narrower than 0.6× PSF FWHM.", fr, 0.6))
        elong, theta = row.get("elongation"), row.get("orientation")
        if elong is not None and theta is not None and np.isfinite(elong) and elong > 3:
            t = abs(((float(theta) + 90) % 180) - 90)
            if min(t, abs(90 - t)) < 5:
                ev.append(Evidence("AST-AXIS-ALIGNED-ELONGATION", MODERATE,
                                   "Strongly elongated along a detector axis (bad column/row, bleed trail, diffraction spike).",
                                   {"elongation": elong, "orientation_deg": float(theta)}, 3))

    centre_ref = [n for n in meas.get("dq_centre_flags", [])
                  if obs.dq_dictionary is not None and obs.dq_dictionary.category_of(n) == dqmod.DETECTOR_REFERENCE]
    if centre_ref and any(e.code == "AST-SHARPER-THAN-PSF" for e in ev):
        ev.append(Evidence("AST-DQ-REFERENCE-COINCIDENT", MODERATE,
                           f"Detector-reference flag(s) {', '.join(centre_ref)} at the centre of a sharper-than-PSF source.",
                           centre_ref))

    # --- saturation / flat top --------------------------------------------
    core, _ = _cut(np.asarray(sci, float), x, y, 1)
    if np.isfinite(core).all() and core.size == 9:
        pk = core.max()
        if pk > 0:
            plateau = int((core >= 0.98 * pk).sum())
            meas["core_plateau_pixels"] = plateau
            if plateau >= 4 and (rms is None or pk > 20 * rms):
                ev.append(Evidence("AST-FLAT-TOP", STRONG, "Flat-topped bright core (saturation or clipping).", plateau, 4))

    # --- PSF residual ------------------------------------------------------
    resid = _gauss_fit(stamp, fwhm)
    meas["psf_residual_fraction"] = resid
    if resid is not None and resid > 0.6 and (row is None or (row.get("snr") or 0) >= 10):
        ev.append(Evidence("AST-PSF-RESIDUAL", INFO,
                           "Large residual after a fixed-width PSF fit: resolved, blended, or non-stellar (not artefact evidence by itself).",
                           resid, 0.6))

    sev = {e.severity for e in ev}
    strength = STRONG if STRONG in sev else MODERATE if MODERATE in sev else "NONE"
    status = (ReviewStatus.REVIEW_RECOMMENDED if strength != "NONE"
              else ReviewStatus.NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS)
    return InspectionResult(float(x), float(y), status, strength, ev, meas)


def inspect_candidates(result, max_candidates: int | None = None) -> list[InspectionResult]:
    """Inspect each candidate row of an ``AnalysisResult``."""
    rows = result.candidates if max_candidates is None else result.candidates.head(max_candidates)
    fwhm = result.run_record.get("psf_fwhm_px_used")
    rms = result.background.median_rms if result.background is not None else None
    out = []
    for _, r in rows.iterrows():
        out.append(inspect_position(result.observation, r["x_centroid"], r["y_centroid"], image=result.image,
                                    psf_fwhm_px=fwhm, rms=rms, row=r.to_dict()))
    return out
