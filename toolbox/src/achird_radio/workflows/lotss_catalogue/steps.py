"""Steps of the LoTSS catalogue workflow: acquire, counts, spectra, report."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.provenance import RunRecord
from achird_radio.multiwavelength import astrometry
from achird_radio.source_finding import catalog as cats
from achird_radio.statistics import populations as pop
from achird_radio.statistics.resample import bootstrap
from achird_radio.visualisation import plots
from achird_radio.workflows.common import Report, read_json

TRUE_ALPHA, TRUE_SCATTER, TRUE_OFFSET = -0.73, 0.22, 0.30
TRUE_PSF = 6.6  # arcsec; the restoring beam is 6. Phase errors that remain after calibration blur real survey images like this
COUNT_NORM, COUNT_SLOPE = 40.0, 2.1


def acquire(cfg: dict[str, Any], out: str | Path) -> None:
    out, f = Path(out), cfg["field"]
    with RunRecord("acquire", out.parent, f | {"seed": cfg["seed"]}, cfg["mode"] == "synthetic") as rec:
        if cfg["mode"] == "synthetic":
            a, b = simulate(f, cfg["seed"])
        else:
            from achird_radio.data_access import astron_vo, catalogs, vo

            p = vo.resolve_target(tuple(f["target"]) if isinstance(f["target"], list) else f["target"])
            a = astron_vo.catalog(f["release"], p, f["radius_deg"])
            if f["comparison"] in astron_vo.COLLECTIONS:
                full = astron_vo.catalog(f["comparison"], p, f["radius_deg"])
                c = astron_vo.get(f["comparison"])
                b = full["ra", "dec", "e_ra", "e_dec", "total_flux", "e_total_flux", "freq"]
                b.meta = {"catalogue": c.title, "beam_arcsec": c.beam_arcsec, "flux_scale_error": f["comparison_flux_scale_error"], **{k: v for k, v in full.meta.items() if k == "corrected_units"}}
            else:
                b = catalogs.radio_fluxes(catalogs.survey(f["comparison"], p, f["radius_deg"]), f["comparison"])
            a.meta.update(ra=p.ra.deg, dec=p.dec.deg)
        if len(a) < 20:
            raise InvalidDataError(f"Only {len(a)} sources in {f['release']} at this position; the field is probably outside the survey.")
        cats.write_catalog(a, out.parent / "lofar.ecsv")
        b.write(out.parent / "comparison.ecsv", overwrite=True)
        rec.metric(n_lofar=len(a), n_comparison=len(b), query=a.meta.get("query"))
        rec.add_output(out.parent / "lofar.ecsv")
        rec.add_output(out.parent / "comparison.ecsv")


def _draw(r: np.random.Generator, area: float, lo: float = 2e-4, hi: float = 5.0) -> np.ndarray:
    """Fluxes from a power law with ``dN/dS`` proportional to ``S^-COUNT_SLOPE``, with ``COUNT_NORM`` sources per square degree above 5 mJy."""
    g = COUNT_SLOPE - 1
    n = r.poisson(COUNT_NORM * area * (lo / 5e-3) ** -g)
    return (lo**-g - r.random(n) * (lo**-g - hi**-g)) ** (-1 / g)


def simulate(f: dict[str, Any], seed: int) -> tuple[Table, Table]:
    r = np.random.default_rng(seed)
    ra0, dec0 = f["target"] if isinstance(f["target"], list) else (180.0, 45.0)
    rad = f["radius_deg"]
    s = _draw(r, np.pi * rad**2)
    n = len(s)
    c = SkyCoord(ra0, dec0, unit="deg").directional_offset_by(r.uniform(0, 360, n) * u.deg, np.degrees(np.arccos(1 - r.random(n) * (1 - np.cos(np.radians(rad))))) * u.deg)
    x = (c.ra.deg - ra0) * np.cos(np.radians(dec0))
    rms = 80e-6 * (1 + 0.5 * (x / rad) ** 2 + 0.3 * (x > 0.5 * rad))  # the noise varies over the field
    alpha = r.normal(TRUE_ALPHA, TRUE_SCATTER, n)
    size = np.where(r.random(n) < 0.15, r.exponential(6.0, n), 0.0)
    maj, mnr = np.hypot(TRUE_PSF, size), np.hypot(TRUE_PSF, 0.5 * size)
    peak = s * 36 / maj / mnr
    obs = peak + rms * r.normal(size=n)
    k = obs > 5 * rms
    e = rms * maj / 6
    snr = np.where(k, obs / rms, np.nan)
    tot = s * (1 + e / s * r.normal(size=n))
    pos = 6.0 / (2.3548 * snr) + 1e-3
    a = Table({"source_id": [f"SIM{i:06d}" for i in range(n)], "ra": c.ra.deg + pos * r.normal(size=n) / 3600 / np.cos(np.radians(dec0)), "dec": c.dec.deg + pos * r.normal(size=n) / 3600, "e_ra": pos, "e_dec": pos,
               "peak_flux": obs, "e_peak_flux": rms, "total_flux": tot, "e_total_flux": e, "maj": maj, "min": mnr, "pa": np.zeros(n), "rms": rms, "freq": np.full(n, 144.0),
               "e_maj": 6.0 / snr})[k]
    for name, unit in {"ra": "deg", "dec": "deg", "e_ra": "arcsec", "e_dec": "arcsec", "peak_flux": "Jy/beam", "e_peak_flux": "Jy/beam", "total_flux": "Jy", "e_total_flux": "Jy", "maj": "arcsec", "min": "arcsec", "pa": "deg", "rms": "Jy/beam",
                       "freq": "MHz", "e_maj": "arcsec"}.items():
        a[name].unit = u.Unit(unit)
    a.meta.update(data_kind="SYNTHETIC", ra=ra0, dec=dec0, beam_arcsec=6.0, n_true_resolved=int(np.sum((size[k] > 4.0) & (snr[k] > 20))), n_true_points=int(np.sum((size[k] == 0) & (snr[k] > 20))))
    s2 = s * (1400 / 144) ** alpha
    o2 = s2 + 4.5e-4 * r.normal(size=n)
    k2 = o2 > f["comparison_limit_mjy"] * 1e-3
    p2 = np.hypot(0.5, 45 / 2.3548 * 4.5e-4 / np.maximum(o2, 1e-4))
    b = Table({"ra": c.ra.deg + (TRUE_OFFSET + p2 * r.normal(size=n)) / 3600 / np.cos(np.radians(dec0)), "dec": c.dec.deg + p2 * r.normal(size=n) / 3600, "total_flux": o2, "e_total_flux": np.full(n, 4.5e-4), "freq": np.full(n, 1400.0),
               "e_ra": p2, "e_dec": p2})[k2]
    for name, unit in {"ra": "deg", "dec": "deg", "total_flux": "Jy", "e_total_flux": "Jy", "freq": "MHz", "e_ra": "arcsec", "e_dec": "arcsec"}.items():
        b[name].unit = u.Unit(unit)
    b.meta.update(data_kind="SYNTHETIC", catalogue="simulated 1.4 GHz survey", beam_arcsec=45.0)
    return a, b


def noise_distribution(t: Table, ra0: float, dec0: float, radius_deg: float, n: int = 60000) -> tuple[np.ndarray, float]:
    """Local noise at points spread evenly over the field, each taken from the nearest source, and the area per point (arcsec²).

    Catalogue noise at the sources alone would favour the deep parts of the field, where more sources are found.
    """
    k = np.arange(n) + 0.5
    c = SkyCoord(ra0, dec0, unit="deg").directional_offset_by(np.degrees(k * np.pi * (3 - np.sqrt(5))) % 360 * u.deg, np.degrees(np.arccos(1 - k / n * (1 - np.cos(np.radians(radius_deg))))) * u.deg)
    i, _, _ = c.match_to_catalog_sky(cats.coords(t))
    area = 2 * np.pi * (1 - np.cos(np.radians(radius_deg))) * (180 / np.pi) ** 2
    return np.asarray(t["rms"], float)[i], area * 3600**2 / n


def counts(cfg: dict[str, Any], cat: str | Path, out: str | Path) -> None:
    out, a, rad = Path(out), cfg["analysis"], cfg["field"]["radius_deg"]
    syn = cfg["mode"] == "synthetic"
    with RunRecord("counts", out.parent, a, syn) as rec:
        rec.add_input(cat)
        t = cats.read_catalog(cat)
        rms, px = noise_distribution(t, t.meta["ra"], t.meta["dec"], rad)
        bright = np.asarray(t["peak_flux"], float) > 20 * np.asarray(t["rms"], float)
        size = cats.resolved_sources(t) if bright.sum() >= 50 else None
        # Sources are detected by their peak. Blurring lowers it, so a point source needs this much more total flux to be found
        blur = max(1.0, size.point_ratio) if size else 1.0
        lo = a["count_min_sigma"] * float(np.median(rms)) * blur
        s = np.asarray(t["total_flux"], float)
        c = pop.source_counts(s, pop.visibility_area(rms * blur, px), np.geomspace(lo, a["count_max_jy"], a["count_bins"] + 1))
        c.write(out.parent / "counts.ecsv", overwrite=True)
        rec.metric(area_deg2=float(px * len(rms) / 3600**2), median_rms_jy=float(np.median(rms)), n=len(t), density_per_deg2=len(t) / float(px * len(rms) / 3600**2), resolved_fraction_bright=float(size.resolved[bright].mean()) if size else None,
                   point_ratio=size.point_ratio if size else None, e_point_ratio=size.e_point_ratio if size else None)
        if syn:  # compare with the counts that the simulation drew from
            g = COUNT_SLOPE - 1
            want = COUNT_NORM * ((c["flux_lo"] / 5e-3) ** -g - (c["flux_hi"] / 5e-3) ** -g)
            got = c["counts"] / np.asarray(c["flux"]) ** 2.5 * (c["flux_hi"] - c["flux_lo"]) * (np.pi / 180) ** 2
            err = np.maximum(c["e_minus"], c["e_plus"]) / np.asarray(c["flux"]) ** 2.5 * (c["flux_hi"] - c["flux_lo"]) * (np.pi / 180) ** 2
            k = np.asarray(c["n"]) >= 5
            rec.metric(count_pull_rms=float(np.sqrt(np.mean(((got - want) / err)[k] ** 2))), count_ratio=float(np.sum(got[k]) / np.sum(want[k])))
        plots.save(plots.source_counts({cfg["field"]["release"]: c}, "Source counts", syn), out.parent / "counts", ("png",))


def spectra(cfg: dict[str, Any], cat: str | Path, other: str | Path, out: str | Path) -> None:
    """Spectral indices of a flux-limited LOFAR sample. Sources without a counterpart give an upper limit on α and stay in the sample; without them the average would be too flat."""
    out, a, f = Path(out), cfg["analysis"], cfg["field"]
    syn = cfg["mode"] == "synthetic"
    with RunRecord("spectra", out.parent, a, syn) as rec:
        rec.add_input(cat)
        rec.add_input(other)
        t, o = cats.read_catalog(cat), Table.read(other)
        c = cats.coords(t)
        _, near, _ = c.match_to_catalog_sky(c, 2)
        inner = c.separation(SkyCoord(t.meta["ra"], t.meta["dec"], unit="deg")).deg < f["radius_deg"] - 0.05
        sel = t[(np.asarray(t["total_flux"]) > a["alpha_min_flux_mjy"] * 1e-3) & (near.arcsec > a["isolation_arcsec"]) & inner]
        if len(sel) < 10:
            raise InvalidDataError(f"Only {len(sel)} isolated sources above {a['alpha_min_flux_mjy']} mJy; use a larger field.")
        for n in ("e_ra", "e_dec"):
            if n not in o.colnames:
                o[n] = np.full(len(o), float(o.meta.get("beam_arcsec", 45.0)) / 10)
        off = astrometry.offset(sel, o, a["match_arcsec"])
        m = cats.match(sel, o, a["match_arcsec"])
        i, j = np.asarray(m["index_a"]), np.asarray(m["index_b"])
        s1, e1, nu1, nu2 = np.asarray(sel["total_flux"], float), np.asarray(sel["e_total_flux"], float), float(sel["freq"][0]), float(o["freq"][0])
        lim = np.ones(len(sel), bool)
        lim[i] = False
        al = cats.spectral_index_limit(s1, nu1, f["comparison_limit_mjy"] * 1e-3, nu2)
        err = np.full(len(sel), np.nan)
        al[i], err[i] = cats.spectral_index(s1[i], e1[i], nu1, np.asarray(o["total_flux"], float)[j], np.asarray(o["e_total_flux"], float)[j], nu2)
        res = Table({"source_id": sel["source_id"], "ra": sel["ra"], "dec": sel["dec"], "s_low_jy": s1, "alpha": al, "e_alpha": err, "upper_limit": lim})
        res.meta.update(convention="S ~ nu^alpha", freq_mhz=[nu1, nu2], data_kind="SYNTHETIC" if syn else "OBSERVATION")
        res.write(out.parent / "alpha.ecsv", overwrite=True)
        km = pop.kaplan_meier(al, lim)
        med = pop.km_median(km)

        def median(k: np.ndarray) -> float:
            k = k.astype(int)
            return pop.km_median(pop.kaplan_meier(al[k], lim[k]))

        b = bootstrap(np.arange(len(al)), median, 300, seed=cfg["seed"])
        sys = float(np.hypot(a["flux_scale_error"], float(o.meta.get("flux_scale_error", 0.03))) / np.log(nu2 / nu1))
        rec.metric(n_sample=len(sel), n_detected=int((~lim).sum()), n_limits=int(lim.sum()), expected_false_matches=m.meta["expected_false"], median_alpha=med, median_alpha_low=b["low"], median_alpha_high=b["high"], median_alpha_systematic=sys,
                   median_alpha_detections_only=float(np.median(al[~lim])), offset_ra_arcsec=off.dra, offset_dec_arcsec=off.ddec, e_offset_ra_arcsec=off.e_dra, e_offset_dec_arcsec=off.e_ddec, comparison=o.meta.get("catalogue"), freq_mhz=[nu1, nu2])
        with plots.style():
            fig, ax = plots._axes()
            ax.step(km["x"], km["cdf"], where="post", color=plots.SERIES[0], label="With upper limits (Kaplan-Meier)")
            x = np.sort(al[~lim])
            ax.step(x, (np.arange(len(x)) + 1) / len(x), where="post", color=plots.SERIES[1], label="Detections only (biased)")
            ax.set(xlabel=f"Spectral index, {nu1:.0f} to {nu2:.0f} MHz", ylabel="Fraction with a smaller index", ylim=(0, 1.02), title="Spectral index distribution")
            ax.legend(loc="upper left")
            plots._synthetic(fig, syn)
        plots.save(fig, out.parent / "alpha", ("png",))
        plt.close("all")


def report(cfg: dict[str, Any], work: str | Path) -> None:
    work, syn = Path(work), cfg["mode"] == "synthetic"
    c, s = (read_json(work / p)["metrics"] for p in ("counts/counts.run.json", "spectra/spectra.run.json"))
    r = Report(f"Catalogue analysis: {cfg['field']['release'] if not syn else 'simulated survey'}", syn)
    r.add("Field", f"{c['area_deg2']:.2f} deg², {c['n']} sources ({c['density_per_deg2']:.0f} per deg²)", n=c["n"], area_deg2=c["area_deg2"])
    r.add("Median noise", f"{c['median_rms_jy'] * 1e6:.0f} µJy/beam", median_rms_jy=c["median_rms_jy"])
    if c["resolved_fraction_bright"] is not None:
        r.add("Total over peak flux of unresolved sources", f"{c['point_ratio']:.3f} ± {c['e_point_ratio']:.3f} (1 without blurring by calibration errors)", point_ratio=c["point_ratio"])
        r.add("Resolved, among sources above 20σ", f"{100 * c['resolved_fraction_bright']:.0f} %", resolved_fraction_bright=c["resolved_fraction_bright"])
    r.add("Median spectral index", f"{s['median_alpha']:.3f} (95 % interval {s['median_alpha_low']:.3f} to {s['median_alpha_high']:.3f}, plus {s['median_alpha_systematic']:.3f} from the flux scales); {s['n_detected']} detections, {s['n_limits']} upper limits", median_alpha=s["median_alpha"])
    r.add("Same, detections only", f"{s['median_alpha_detections_only']:.3f} (biased, for comparison)", median_alpha_detections_only=s["median_alpha_detections_only"])
    r.add("Offset, comparison minus LOFAR", f"{s['offset_ra_arcsec']:+.2f} ± {s['e_offset_ra_arcsec']:.2f}″ in RA, {s['offset_dec_arcsec']:+.2f} ± {s['e_offset_dec_arcsec']:.2f}″ in Dec", offset_ra_arcsec=s["offset_ra_arcsec"], offset_dec_arcsec=s["offset_dec_arcsec"])
    if syn:
        r.check("median spectral index", s["median_alpha"], TRUE_ALPHA - 0.04, TRUE_ALPHA + 0.04, f"True value {TRUE_ALPHA}.")
        r.check("RA offset (sigma from truth)", abs(s["offset_ra_arcsec"] - TRUE_OFFSET) / s["e_offset_ra_arcsec"], 0, 4, f"True value {TRUE_OFFSET}″.")
        r.check("source counts, total against truth", c["count_ratio"], 0.93, 1.07)
        r.check("source counts, rms pull", c["count_pull_rms"], 0, 1.7)
        if c["point_ratio"] is None:
            r.not_run("total over peak flux of unresolved sources", "Too few bright sources to measure it.")
        else:
            r.check("total over peak flux of unresolved sources", c["point_ratio"], TRUE_PSF**2 / 36 - 0.02, TRUE_PSF**2 / 36 + 0.02, f"True value {TRUE_PSF**2 / 36:.2f}.")
    else:
        r.check("median spectral index", s["median_alpha"], -1.0, -0.5, "Published medians between 150 MHz and 1.4 GHz lie near -0.7 to -0.8.")
        r.check("astrometric offset (arcsec)", float(np.hypot(s["offset_ra_arcsec"], s["offset_dec_arcsec"])), 0, 1.5)
        if c["point_ratio"] is None:
            r.not_run("blurring of unresolved sources", "It takes 50 bright sources to measure. The source counts and the resolved fraction are not corrected for it.")
    r.check("chance matches (fraction)", s["expected_false_matches"] / max(1, s["n_detected"]), 0, 0.05)
    r.figures += [("counts/counts.png", "Euclidean-normalised source counts"), ("spectra/alpha.png", "Cumulative distribution of the spectral index")]
    r.limits += ["The counts are not corrected for Eddington bias, for resolved sources below the peak-flux limit, or for sources that the catalogue splits into components.",
                 "The two surveys have different beams. Only isolated sources are used, but flux that the smaller beam resolves out still makes spectra look flatter or steeper.",
                 "The noise map is made from the noise at the catalogued sources. Use the survey's own rms images for precise counts."]
    r.write(work)
