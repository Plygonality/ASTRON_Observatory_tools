"""Steps of the multi-wavelength workflow: acquire, identify, photometry, spectra, report."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np
from astropy import units as u
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import make_wcs
from achird_radio.core.provenance import RunRecord
from achird_radio.multiwavelength import astrometry, crossid, forced, sed
from achird_radio.source_finding import catalog as cats
from achird_radio.visualisation import plots
from achird_radio.workflows.common import Report, read_json, write_json

logger = logging.getLogger(__name__)
TRUE_Q0, TRUE_OFFSET, ZERO_POINT = 0.8, (0.35, -0.20), 28.0


def _val(c) -> np.ndarray:
    return np.ma.filled(np.ma.asarray(getattr(c, "value", c), float), np.nan)


def acquire(cfg: dict[str, Any], out: str | Path) -> None:
    out, f, o = Path(out), cfg["field"], cfg["optical"]
    syn = cfg["mode"] == "synthetic"
    with RunRecord("acquire", out.parent, {**f, **o, "seed": cfg["seed"]}, syn) as rec:
        paths = simulate(out.parent.resolve(), f, cfg["seed"]) if syn else _live(cfg, out.parent.resolve())
        write_json(out.parent / "input.json", paths)
        for p in (paths["radio"], paths["optical"], paths["image"], *paths["surveys"].values()):
            if p:
                rec.add_input(p)
        rec.metric(n_radio=len(Table.read(paths["radio"])), n_optical=len(Table.read(paths["optical"])))


def _live(cfg, dest: Path) -> dict[str, Any]:
    from achird.crossmatch.catalogs import CATALOGS

    from achird_radio.data_access import astron_vo, catalogs, space, vo

    f, o = cfg["field"], cfg["optical"]
    pos = vo.resolve_target(tuple(f["target"]) if isinstance(f["target"], list) else f["target"])
    rad = f["radius_arcmin"] / 60
    out: dict[str, Any] = {"surveys": {}, "truth": None, "image": o["image"], "mag": o["mag_column"] or "mag"}
    radio = cats.read_catalog(f["radio_catalog"]) if f["radio_catalog"] else astron_vo.catalog(f["radio"], pos, rad)
    if len(radio) == 0:
        raise InvalidDataError(f"{f['radio']} has no sources here; the field is outside the survey.")
    out["radio"] = str(cats.write_catalog(radio, dest / "radio.ecsv"))
    if o["catalog"]:
        out["optical"] = str(Path(o["catalog"]).resolve())
    else:
        t = catalogs.survey(o["survey"], pos, rad)
        c = CATALOGS[o["survey"]]
        mags = [o["mag_column"]] if o["mag_column"] else [m for m in ("imag", "iMeanKronMag", "Kmag", "Gmag", "W1mag", "gmag") if m in t.colnames]
        if not mags or mags[0] not in t.colnames:
            raise InvalidDataError(f"No magnitude column was found; set optical.mag_column to one of {t.colnames}.")
        q = Table({"ra": _val(t[c.ra_cols[0]]), "dec": _val(t[c.dec_cols[0]]), "mag": _val(t[mags[0]])})
        out["mag"] = "mag"
        q[np.isfinite(q["mag"])].write(dest / "optical.ecsv", overwrite=True)
        out["optical"] = str(dest / "optical.ecsv")
    for s in f["radio_surveys"]:
        t = catalogs.radio_fluxes(catalogs.survey(s, pos, rad), s)
        if len(t):
            t.write(dest / f"{s}.ecsv", overwrite=True)
            out["surveys"][s] = str(dest / f"{s}.ecsv")
    if not o["image"] and o["mast_missions"]:
        t = space.mast_search(pos, f["radius_arcmin"], tuple(o["mast_missions"]))
        if o["mast_filter"] and len(t):
            t = t[[o["mast_filter"].upper() in str(x).upper() for x in t["filters"]]]
        if len(t) == 0:
            raise InvalidDataError("MAST has no public image with these settings.")
        p = space.mast_products(t[:1])
        keep = [str(n).endswith(("_i2d.fits", "_drc.fits", "_drz.fits")) for n in p["productFilename"]]
        got = space.mast_download(p[keep], dest / "mast")
        got.raise_on_failure()
        if not got.done:
            raise InvalidDataError("The observation has no drizzled image (_i2d, _drc or _drz).")
        out["image"] = str(Path(got.done[0].path).resolve())
    return out


def simulate(dest: Path, f: dict[str, Any], seed: int) -> dict[str, Any]:
    """400 radio sources, 80 % with a counterpart; 40 near-infrared objects per square arcminute; a small image of the centre; radio surveys at 54, 1400 and 3000 MHz."""
    r = np.random.default_rng(seed)
    ra0, dec0 = f["target"] if isinstance(f["target"], list) else (150.12, 2.21)
    n, half = 400, 20 / 60
    cd = np.cos(np.radians(dec0))
    x, y = r.uniform(-half, half, n), r.uniform(-half, half, n)
    flux = 3e-4 * (1 - r.random(n)) ** (-1 / 1.1)
    snr = np.clip(flux / 4e-5, 5, 400)
    e = np.hypot(6 / 2.3548 / snr, 0.05)
    alpha = r.normal(-0.75, 0.2, n)
    a = Table({"source_id": [f"RAD{i:04d}" for i in range(n)], "ra": ra0 + (x + e * r.normal(size=n) / 3600) / cd, "dec": dec0 + y + e * r.normal(size=n) / 3600, "e_ra": e, "e_dec": e, "peak_flux": flux, "e_peak_flux": np.full(n, 4e-5),
               "total_flux": flux * (1 + 0.03 * r.normal(size=n)) + 4e-5 * r.normal(size=n), "e_total_flux": np.hypot(4e-5, 0.03 * flux), "maj": np.full(n, 6.0), "min": np.full(n, 6.0), "pa": np.zeros(n), "rms": np.full(n, 4e-5), "freq": np.full(n, 144.0)})
    for c, unit in {"ra": "deg", "dec": "deg", "e_ra": "arcsec", "e_dec": "arcsec", "peak_flux": "Jy/beam", "e_peak_flux": "Jy/beam", "total_flux": "Jy", "e_total_flux": "Jy", "maj": "arcsec", "min": "arcsec", "pa": "deg", "rms": "Jy/beam", "freq": "MHz"}.items():
        a[c].unit = u.Unit(unit)
    has = r.random(n) < TRUE_Q0
    k = np.nonzero(has)[0]
    nb = int(40 * (120 * half) ** 2)
    ox, oy = np.r_[x[k], r.uniform(-half, half, nb)], np.r_[y[k], r.uniform(-half, half, nb)]
    mag = np.r_[np.clip(r.normal(21.0, 1.6, len(k)), 16, 27), 27 - r.exponential(1.5, nb)]
    z = np.r_[np.clip(r.gamma(3.0, 0.3, len(k)), 0.05, 4), np.full(nb, np.nan)]
    ox, oy = ox + TRUE_OFFSET[0] / 3600, oy + TRUE_OFFSET[1] / 3600  # the two reference frames differ
    o = Table({"ra": ra0 + (ox + 0.05 * r.normal(size=len(ox)) / 3600) / cd, "dec": dec0 + oy + 0.05 * r.normal(size=len(oy)) / 3600, "mag": mag + 0.05 * r.normal(size=len(mag)), "redshift": z})
    out: dict[str, Any] = {"radio": str(cats.write_catalog(a, dest / "radio.ecsv")), "optical": str(dest / "optical.ecsv"), "image": str(dest / "image.fits"), "mag": "mag", "surveys": {}, "truth": str(dest / "truth.ecsv")}
    o.meta["data_kind"] = "SYNTHETIC"
    o.write(dest / "optical.ecsv", overwrite=True)
    index = np.full(n, -1)
    index[k] = np.arange(len(k))
    Table({"index_optical": index, "alpha": alpha, "mag": np.r_[mag, np.nan][index]}).write(dest / "truth.ecsv", overwrite=True)
    npix, cell = 4000, 0.15
    w = make_wcs(ra0, dec0, npix, cell, "TAN")
    img = r.normal(0, 0.02, (npix, npix)).astype(np.float32) + 0.1
    px, py = w.world_to_pixel_values(np.asarray(ra0 + ox / cd), np.asarray(dec0 + oy))
    s = 0.30 / cell / 2.3548
    g = np.arange(-9, 10)
    for i in np.nonzero((px > 12) & (px < npix - 13) & (py > 12) & (py < npix - 13))[0]:
        cx, cy = int(round(px[i])), int(round(py[i]))
        d = np.exp(-0.5 * ((g[None] + cx - px[i]) ** 2 + (g[:, None] + cy - py[i]) ** 2) / s**2)
        img[cy - 9:cy + 10, cx - 9:cx + 10] += 10 ** (-0.4 * (mag[i] - ZERO_POINT)) * d / (2 * np.pi * s**2)
    h = w.to_header()
    h["SYNTHET"], h["PHOTZP"], h["BUNIT"] = True, ZERO_POINT, "count"
    fits.PrimaryHDU(img, h).writeto(dest / "image.fits", overwrite=True)
    for name, freq, noise, limit in (("low54", 54e6, 1.5e-3, 5), ("mid1400", 1.4e9, 3e-5, 5), ("high3000", 3e9, 5e-6, 5)):
        v = flux * (freq / 144e6) ** alpha
        v = v * (1 + 0.03 * r.normal(size=n)) + noise * r.normal(size=n)
        q = v > limit * noise
        t = Table({"ra": ra0 + x[q] / cd, "dec": dec0 + y[q], "total_flux": v[q] * u.Jy, "e_total_flux": np.hypot(noise, 0.03 * v[q]) * u.Jy, "freq": np.full(q.sum(), freq / 1e6) * u.MHz}, meta={"catalogue": name, "limit_jy": limit * noise, "data_kind": "SYNTHETIC"})
        t.write(dest / f"{name}.ecsv", overwrite=True)
        out["surveys"][name] = str(dest / f"{name}.ecsv")
    return out


def identify(cfg: dict[str, Any], acquired: str | Path, out: str | Path) -> None:
    """Remove the offset between the catalogues, then compute likelihood ratios for every candidate counterpart."""
    out, m = Path(out), cfg["matching"]
    syn, paths = cfg["mode"] == "synthetic", read_json(Path(acquired).parent / "input.json")
    with RunRecord("identify", out.parent, m, syn) as rec:
        a, b = cats.read_catalog(paths["radio"]), Table.read(paths["optical"])
        for c in ("ra", "dec", paths["mag"]):
            if c not in b.colnames:
                raise InvalidDataError(f"The optical catalogue has no column {c!r}: {b.colnames}.")
        off = astrometry.offset(a, b, m["register_arcsec"], seed=cfg["seed"])
        moved = astrometry.apply(a, off)
        r = crossid.identify(moved, b, paths["mag"], sigma_extra_arcsec=m["sigma_extra_arcsec"], seed=cfg["seed"])
        cats.write_catalog(moved, out.parent / "radio_registered.ecsv")
        i = np.asarray(r.best["index_b"], int)
        t = Table({"source_id": a["source_id"], "index_optical": i, "reliability": _val(r.best["reliability"])})
        z = _val(b[m["redshift_column"]]) if m["redshift_column"] else _val(b["redshift"]) if syn else np.full(len(b), np.nan)
        for name, col in (("ra_optical", _val(b["ra"])), ("dec_optical", _val(b["dec"])), ("mag", _val(b[paths["mag"]])), ("redshift", z)):
            t[name] = np.where(i >= 0, col[np.maximum(i, 0)], np.nan)
        t.write(out.parent / "identifications.ecsv", overwrite=True)
        r.candidates.write(out.parent / "candidates.ecsv", overwrite=True)
        rec.metric(offset_ra_arcsec=off.dra, offset_dec_arcsec=off.ddec, e_offset_ra_arcsec=off.e_dra, e_offset_dec_arcsec=off.e_ddec, q0=r.q0, threshold=r.threshold, completeness=r.completeness, reliability=r.reliability, n_radio=len(a), n_identified=int((i >= 0).sum()),
                   false_fraction=float(r.random_rate * (1 - r.q0) * len(a) / max(1, (i >= 0).sum())))
        if paths["truth"]:
            tr = np.asarray(Table.read(paths["truth"])["index_optical"])
            rec.metric(true_reliability=float(np.mean(i[i >= 0] == tr[i >= 0])), true_completeness=float(np.mean(i[tr >= 0] == tr[tr >= 0])))


def photometry(cfg: dict[str, Any], acquired: str | Path, matched: str | Path, out: str | Path) -> None:
    """Aperture photometry on the image at the position of each counterpart, or at the registered radio position when there is none."""
    out, o = Path(out), cfg["optical"]
    syn, paths = cfg["mode"] == "synthetic", read_json(Path(acquired).parent / "input.json")
    with RunRecord("photometry", out.parent, o, syn) as rec:
        if not paths["image"]:
            rec.metric(skipped="no image was given")
            return
        ids = Table.read(Path(matched).parent / "identifications.ecsv")
        rad = Table.read(Path(matched).parent / "radio_registered.ecsv")
        with fits.open(paths["image"]) as h:
            k = next(i for i, x in enumerate(h) if x.data is not None and x.data.ndim == 2)
            data, hd = np.asarray(h[k].data, float), {**dict(h[0].header), **dict(h[k].header)}
            w = WCS(h[k].header)
        found = np.asarray(ids["index_optical"]) >= 0
        ra, dec = np.where(found, _val(ids["ra_optical"]), _val(rad["ra"])), np.where(found, _val(ids["dec_optical"]), _val(rad["dec"]))
        p = forced.aperture(data, w, ra, dec, o["aperture_arcsec"], (2.0 * o["aperture_arcsec"], 3.5 * o["aperture_arcsec"]), aperture_correction=o["aperture_correction"])
        lim = forced.detections_and_limits(_val(p["flux"]), _val(p["e_flux"]))
        t = Table({"source_id": ids["source_id"], "at_counterpart": found, "flux": _val(p["flux"]), "e_flux": _val(p["e_flux"]), "detected": lim["detected"], "limit": lim["limit"]})
        # Calibration: a zero point in the header (AB magnitude of one unit), or surface brightness in MJy/sr as JWST images have it
        unit = str(hd.get("BUNIT", ""))
        zp = float(hd["PHOTZP"]) if "PHOTZP" in hd else None
        if zp is None and unit.replace(" ", "").lower() == "mjy/sr":
            zp = 8.90 - 2.5 * np.log10(1e6 * abs(np.linalg.det(w.pixel_scale_matrix)) * (np.pi / 180) ** 2)
        if zp is None and {"PHOTFLAM", "PHOTPLAM"} <= set(hd):  # HST, with data in electrons/s
            zp = -2.5 * np.log10(hd["PHOTFLAM"]) - 5 * np.log10(hd["PHOTPLAM"]) - 2.408
        if zp is not None:
            with np.errstate(invalid="ignore", divide="ignore"):
                t["mag_ab"] = np.where(t["detected"], zp - 2.5 * np.log10(t["flux"]), np.nan)
                t["mag_ab_limit"] = np.where(~np.asarray(t["detected"]), zp - 2.5 * np.log10(t["limit"]), np.nan)
        t.write(out.parent / "forced.ecsv", overwrite=True)
        cover = np.isfinite(t["flux"])
        rec.metric(covered=int(cover.sum()), detected=int(np.sum(np.asarray(t["detected"]) & cover)), zero_point=zp, image_unit=unit)
        if paths["truth"] and zp is not None:
            d = (np.asarray(t["mag_ab"]) - np.asarray(ids["mag"]))[found & (np.asarray(t["flux"]) > 20 * np.asarray(t["e_flux"]))]
            rec.metric(mag_difference=float(np.nanmedian(d)))


def spectra(cfg: dict[str, Any], acquired: str | Path, matched: str | Path, out: str | Path) -> None:
    """Radio spectra from all surveys, and radio luminosities for sources with a redshift."""
    out, m = Path(out), cfg["matching"]
    syn, paths = cfg["mode"] == "synthetic", read_json(Path(acquired).parent / "input.json")
    with RunRecord("spectra", out.parent, m, syn) as rec:
        a, ids = cats.read_catalog(paths["radio"]), Table.read(Path(matched).parent / "identifications.ecsv")
        nu, s, e = [float(a["freq"][0]) * 1e6], [_val(a["total_flux"])], [_val(a["e_total_flux"])]
        for name, p in paths["surveys"].items():
            t = Table.read(p)
            x = cats.match(a, t, m["radio_match_arcsec"])
            v, ev = np.full(len(a), np.nan), np.full(len(a), np.nan)
            v[np.asarray(x["index_a"])], ev[np.asarray(x["index_a"])] = _val(t["total_flux"])[np.asarray(x["index_b"])], _val(t["e_total_flux"])[np.asarray(x["index_b"])]
            nu.append(float(t["freq"][0]) * 1e6)
            s.append(v)
            e.append(ev)
            rec.metric(**{f"{name}_matches": len(x), f"{name}_expected_false": x.meta["expected_false"]})
        s, e = np.array(s).T, np.array(e).T
        f = cats.fit_spectra(nu, s, e, nu0=1.4e9)
        z = _val(ids["redshift"])
        al = _val(f["alpha"])
        lum = np.full(len(a), np.nan)
        k = np.isfinite(z) & np.isfinite(al)
        if k.any():
            lum[k] = sed.radio_luminosity(s[k, 0], nu[0], 1.4e9, al[k], z[k])
        t = Table({"source_id": a["source_id"], "alpha": al, "e_alpha": _val(f["e_alpha"]), "n_frequencies": np.isfinite(s).sum(1), "redshift": z, "l_1400_w_hz": lum})
        for i, x in enumerate(nu):
            t[f"s_{x / 1e6:.0f}_jy"], t[f"e_{x / 1e6:.0f}_jy"] = s[:, i], e[:, i]
        t.meta.update(convention="S ~ nu^alpha", data_kind="SYNTHETIC" if syn else "OBSERVATION")
        t.write(out.parent / "spectra.ecsv", overwrite=True)
        best = int(np.nanargmax(np.where(t["n_frequencies"] == t["n_frequencies"].max(), s[:, 0], np.nan)))
        g = np.isfinite(s[best])
        models = {"Power law": sed.fit("power_law", np.array(nu)[g], s[best][g], e[best][g])}
        if g.sum() >= 4:
            models["Curved"] = sed.fit("curved_power_law", np.array(nu)[g], s[best][g], e[best][g])
        plots.save(plots.sed(np.array(nu)[g], s[best][g], e[best][g], None, models, f"Radio spectrum of {a['source_id'][best]}", syn), out.parent / "sed", ("png",))
        rec.metric(n_fitted=int(np.isfinite(al).sum()), median_alpha=float(np.nanmedian(al)), n_luminosity=int(np.isfinite(lum).sum()))
        if paths["truth"]:
            tr = np.asarray(Table.read(paths["truth"])["alpha"])
            p = (al - tr) / _val(f["e_alpha"])
            rec.metric(alpha_pull_scatter=float(1.4826 * np.nanmedian(np.abs(p - np.nanmedian(p)))), alpha_bias=float(np.nanmedian(al - tr)))


def report(cfg: dict[str, Any], work: str | Path) -> None:
    work, syn = Path(work), cfg["mode"] == "synthetic"
    i, p, s = (read_json(work / x)["metrics"] for x in ("match/identify.run.json", "photometry/photometry.run.json", "spectra/spectra.run.json"))
    r = Report("Radio sources with optical and infrared counterparts", syn)
    r.add("Offset, optical minus radio", f"{i['offset_ra_arcsec']:+.3f} ± {i['e_offset_ra_arcsec']:.3f}″ in RA, {i['offset_dec_arcsec']:+.3f} ± {i['e_offset_dec_arcsec']:.3f}″ in Dec (removed)", offset_ra_arcsec=i["offset_ra_arcsec"], offset_dec_arcsec=i["offset_dec_arcsec"])
    r.add("Identified", f"{i['n_identified']} of {i['n_radio']}; estimated reliability {i['reliability']:.3f}, completeness {i['completeness']:.3f}", n_identified=i["n_identified"], reliability=i["reliability"], completeness=i["completeness"])
    r.add("Fraction of radio sources with a detectable counterpart", f"{i['q0']:.2f}", q0=i["q0"])
    if "covered" in p:
        r.add("Forced photometry", f"{p['covered']} sources on the image, {p['detected']} above 3σ", covered=p["covered"], detected=p["detected"])
    r.add("Radio spectra", f"{s['n_fitted']} sources, median index {s['median_alpha']:.3f}", median_alpha=s["median_alpha"])
    r.add("Radio luminosities", f"{s['n_luminosity']} sources with a redshift", n_luminosity=s["n_luminosity"])
    if syn:
        r.check("RA offset (sigma from truth)", abs(i["offset_ra_arcsec"] - TRUE_OFFSET[0]) / i["e_offset_ra_arcsec"], 0, 4)
        r.check("true reliability minus estimate", i["true_reliability"] - i["reliability"], -0.05, 0.05, "The estimate comes from the likelihood ratios alone.")
        r.check("true reliability", i["true_reliability"], 0.9, 1)
        r.check("true completeness", i["true_completeness"], 0.85, 1)
        r.check("fraction with counterparts", i["q0"], TRUE_Q0 - 0.08, TRUE_Q0 + 0.08)
        r.check("forced magnitude minus catalogue", p["mag_difference"], -0.03, 0.06, "The aperture misses 1.8 % of the light of a point source (0.02 mag).")
        r.check("spectral index bias", s["alpha_bias"], -0.02, 0.02)
        r.check("spectral index pulls, scatter", s["alpha_pull_scatter"], 0.7, 1.3)
    r.check("false identifications expected from random positions (fraction)", i["false_fraction"], 0, 0.15, "The same search at random positions, for the sources without a counterpart. It does not use the estimated reliability.")
    if not syn:
        r.check("reliability", i["reliability"], 0.85, 1, "Below this, use a smaller sigma_extra_arcsec, a deeper catalogue in another band, or visual inspection.")
    r.figures.append(("spectra/sed.png", "Radio spectrum of the brightest source seen at every frequency"))
    r.limits += ["Likelihood ratios suit compact sources. Large double or complex sources need visual inspection.", "The radio surveys have different beams; extended sources and blends give wrong spectral indices.",
                 "Sources missing from a survey are left out of that point of the spectrum. The LoTSS catalogue workflow shows how to include limits.", "Luminosities use the fitted spectral index for the K-correction."]
    r.write(work)
