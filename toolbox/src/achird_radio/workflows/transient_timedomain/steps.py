"""Steps of the time-domain workflow: acquire, image series, single pulses, report. The two searches are independent, and either can be left out in live mode."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits
from astropy.table import Table, vstack
from astropy.time import Time
from scipy.stats import poisson

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import Beam, read_image
from achird_radio.core.provenance import RunRecord
from achird_radio.core.simulate import convolve, noise_image
from achird_radio.source_finding import catalog as cats
from achird_radio.source_finding import gaussfit
from achird_radio.time_domain import filterbank as F
from achird_radio.time_domain import imageseries as I
from achird_radio.time_domain import singlepulse as S
from achird_radio.visualisation import plots
from achird_radio.workflows.common import Report, read_json, write_json

PULSE = {"dm": 557.0, "time_s": 9.0, "width_s": 0.006, "snr": 22.0}


def acquire(cfg: dict[str, Any], out: str | Path) -> None:
    out, d = Path(out), cfg["data"]
    syn = cfg["mode"] == "synthetic"
    with RunRecord("acquire", out.parent, {**d, "seed": cfg["seed"]}, syn) as rec:
        if syn:
            paths = simulate(out.parent.resolve(), cfg["seed"])
        else:
            if not d["images"] and not d["beamformed"]:
                raise InvalidDataError("Set data.images or data.beamformed.")
            if d["mjd"] and len(d["mjd"]) != len(d["images"]):
                raise InvalidDataError(f"{len(d['images'])} images but {len(d['mjd'])} dates.")
            mjd = [float(x) for x in d["mjd"]] or [_date(p) for p in d["images"]]
            paths = {"images": [str(Path(p).resolve()) for p in d["images"]], "mjd": mjd, "reference": str(Path(d["reference"]).resolve()) if d["reference"] else None, "beamformed": [str(Path(p).resolve()) for p in d["beamformed"]], "truth": None}
        write_json(out.parent / "input.json", paths)
        for p in [*paths["images"], *paths["beamformed"]]:
            rec.add_input(p)


def _date(path: str) -> float:
    v = fits.getheader(path).get("DATE-OBS")
    if not v:
        raise InvalidDataError(f"{path} has no DATE-OBS; set data.mjd.")
    return float(Time(v).mjd)


def simulate(dest: Path, seed: int) -> dict[str, Any]:
    r = np.random.default_rng(seed)
    n, b, sigma = 384, Beam(18.0, 14.0, 30.0), 1e-3
    y, x = (a.ravel() for a in np.mgrid[40:360:62, 40:360:62])
    flux = r.permutation(np.geomspace(0.02, 0.4, len(x)))
    var, dates = int(np.argsort(flux)[len(flux) // 2]), 60200 + np.arange(14) * 5.0 + r.uniform(0, 0.4, 14)
    scale = 1 + 0.07 * r.normal(size=14)
    curve = flux[var] * (1 + 0.4 * np.sin(np.arange(14) * 0.9))
    tr = {"x": 71, "y": 133, "epoch": 8, "flux": 0.012}
    names = []
    for k in range(14):
        img = noise_image(210.0, 50.0, n, 4.0, b, sigma, 1.355e9, 100 * seed + k)
        m = np.zeros((n, n))
        m[y, x] = flux
        m[y[var], x[var]] = curve[k]
        if k == tr["epoch"]:
            m[tr["y"], tr["x"]] = tr["flux"]
        img.data = (img.data + convolve(m, img)) * scale[k]
        names.append(str(img.write(dest / f"epoch{k:02d}.fits")))
    w = img.wcs
    fb = S.simulate(n_time=8192, seed=seed)
    fb = S.inject_pulse(fb, PULSE["dm"], PULSE["time_s"], PULSE["width_s"], PULSE["snr"])
    fb.data[:, 2000:2004] += 25  # broadband interference without dispersion
    fb.data[50:53] += 90 * np.sin(np.arange(fb.data.shape[1]) / 40)
    fb.data[:] = np.clip(fb.data, 0, 255)  # strong interference saturates 8-bit data in real recordings too
    F.write_sigproc(dest / "beam.fil", fb)
    pos = lambda i, j: [float(q) for q in w.pixel_to_world_values(i, j)]  # noqa: E731
    return {"images": names, "mjd": [float(q) for q in dates], "reference": None, "beamformed": [str(dest / "beam.fil")],
            "truth": {"variable": pos(x[var], y[var]), "transient": pos(tr["x"], tr["y"]), "transient_epoch": tr["epoch"], "scale": [float(q) for q in scale], "modulation": float(np.std(curve, ddof=1) / np.mean(curve)), "pulse": PULSE}}


def image_series(cfg: dict[str, Any], acquired: str | Path, out: str | Path) -> None:
    """Light curves at the positions of a deep catalogue, flux-scale alignment, variability statistics, and a search for sources that are not in the catalogue."""
    out, c = Path(out), cfg["images"]
    syn, d = cfg["mode"] == "synthetic", read_json(Path(acquired).parent / "input.json")
    with RunRecord("images", out.parent, c, syn) as rec:
        if len(d["images"]) < 2:
            rec.metric(skipped="fewer than two images")
            return
        imgs = [read_image(p) for p in d["images"]]
        shape = {i.data.shape for i in imgs}
        if len(shape) > 1 or any(not np.allclose(i.wcs.wcs.crval, imgs[0].wcs.wcs.crval) or not np.allclose(i.pixel_scale, imgs[0].pixel_scale) for i in imgs):
            raise InvalidDataError("The images have different grids. Regrid them first with achird_radio.imaging.mosaic.")
        if any(i.beam != imgs[0].beam for i in imgs):
            raise InvalidDataError("The images have different beams, which makes extended sources vary. Convolve them to one beam first (convolve_to_beam, common_beam).")
        if d["reference"]:
            ref = cats.read_catalog(d["reference"])
        else:  # median over the epochs, so that a source that is bright only once does not enter the reference catalogue
            ref = gaussfit.find_sources(imgs[0].replace(data=np.median([np.asarray(i.data, float) for i in imgs], 0)), gaussfit.FinderConfig(6.0, 3.0))
        cats.write_catalog(ref, out.parent / "reference.ecsv")
        mjd = np.array(d["mjd"])
        lc = I.build(imgs, mjd, np.asarray(ref["ra"], float), np.asarray(ref["dec"], float))
        if c["align_flux_scale"]:
            lc = I.align_flux_scale(lc, c["align_min_snr"])
        t = I.variability(lc)
        sel = I.select_variables(t, c["false_discovery_rate"], c["min_modulation"])
        t.add_column(ref["source_id"], 0, "source_id")
        t["variable"] = sel
        t.meta["data_kind"] = "SYNTHETIC" if syn else "OBSERVATION"
        t.write(out.parent / "variability.ecsv", overwrite=True)
        Table({"source_id": np.repeat(np.asarray(ref["source_id"]), len(mjd)), "mjd": np.tile(mjd, len(ref)), "flux_jy": lc.flux.ravel(), "e_flux_jy": lc.err.ravel()}, meta={"data_kind": "SYNTHETIC" if syn else "OBSERVATION"}).write(out.parent / "light_curves.ecsv", overwrite=True)
        tr = I.find_transients(imgs, mjd, ref, c["transient_sigma"])
        tr.meta["data_kind"] = "SYNTHETIC" if syn else "OBSERVATION"
        tr.write(out.parent / "transient_candidates.ecsv", overwrite=True)
        im = imgs[0]
        area = float(np.isfinite(im.data).sum() * im.pixel_area / 3600**2)
        dens = I.surface_density(len(tr), area, len(imgs))
        rec.metric(n_epochs=len(imgs), n_sources=len(ref), n_variable=int(sel.sum()), n_transients=len(tr), area_deg2=area, transient_density_per_deg2=dens[0], transient_density_95=[dens[1], dens[2]], median_eta=float(np.nanmedian(np.asarray(t["eta"])[~sel])),
                   flux_scales=[float(x) for x in lc.scale] if lc.scale is not None else None)
        show = [i for i in np.argsort(-np.asarray(t["eta"], float))][:3]
        plots.save(plots.light_curves(mjd, {f"{ref['source_id'][i]}{'  (variable)' if sel[i] else ''}": (lc.flux[i], lc.err[i]) for i in show}, title="The three most variable sources", synthetic=syn), out.parent / "light_curves", ("png",))
        if d["truth"]:
            p = d["truth"]
            near = lambda tab, q: np.hypot((np.asarray(tab["ra"], float) - q[0]) * np.cos(np.radians(q[1])), np.asarray(tab["dec"], float) - q[1]) * 3600 < 4  # noqa: E731
            v = near(ref, p["variable"])
            g = np.asarray(lc.scale) * np.array(p["scale"])
            rec.metric(true_variable_found=bool((v & sel).any()), false_variables=int((sel & ~v).sum()), modulation_ratio=float(np.asarray(t["m_debiased"])[v][0] / p["modulation"]), scale_scatter=float(np.std(g / g.mean())),
                       true_transient_found=bool(len(tr) and (near(tr, p["transient"]) & (np.asarray(tr["epoch"]) == p["transient_epoch"])).any()), false_transients=int(len(tr) - near(tr, p["transient"]).sum()) if len(tr) else 0)


def _open(path: str, start_s: float, length_s: float) -> F.Filterbank | None:
    """Part of a file, or None past its end."""
    if Path(path).suffix.lower() in (".fil", ".sigproc"):
        head = F.read_sigproc(path, 0, 1)
        i, n = int(start_s / head.tsamp), int(length_s / head.tsamp)
        fb = F.read_sigproc(path, i, n) if i < head.header["n_samples_file"] else None
    else:
        with fits.open(path) as h:
            hd = h["SUBINT"].header
            step, total = hd["NSBLK"] * hd["TBIN"], hd["NAXIS2"]
        i, n = int(start_s / step), max(1, int(np.ceil(length_s / step)))
        fb = F.read_psrfits(path, i, min(n, total - i)) if i < total else None
    return fb if fb is not None and fb.data.shape[1] > 1 else None


def single_pulses(cfg: dict[str, Any], acquired: str | Path, out: str | Path) -> None:
    """Search every file in overlapping pieces. The overlap is the dispersion delay at the highest DM, so a pulse at the end of a piece is found in the next one."""
    out, c = Path(out), cfg["pulses"]
    syn, d = cfg["mode"] == "synthetic", read_json(Path(acquired).parent / "input.json")
    with RunRecord("pulses", out.parent, c, syn) as rec:
        if not d["beamformed"]:
            rec.metric(skipped="no beam-formed data")
            return
        sc = S.SearchConfig(threshold=c["threshold"], max_width_s=c["max_width_s"], zero_dm=c["zero_dm"])
        found, best, total, expected = [], None, 0.0, 0.0
        null, null_expected = 0, 0.0
        for path in d["beamformed"]:
            start = 0.0
            while (fb := _open(path, start, c["chunk_s"])) is not None:
                length = fb.data.shape[1] * fb.tsamp
                delay = float(S.dispersion_delay(c["dm_max"], fb.freq.min()) - S.dispersion_delay(c["dm_max"], fb.freq.max()))
                if length <= 1.2 * delay:
                    if start == 0:
                        raise InvalidDataError(f"{path}: {length:.1f} s of data, but the delay at DM {c['dm_max']} is {delay:.1f} s. Raise pulses.chunk_s or lower pulses.dm_max.")
                    break
                t = S.search(fb, S.dm_plan(fb, c["dm_max"]), sc)
                expected += t.meta["expected_false"]
                if start == 0:  # reversed in time, a dispersed pulse no longer fits any DM, while noise and interference stay as they are
                    back = S.search(replace(fb, data=np.asarray(fb.data)[:, ::-1]), S.dm_plan(fb, c["dm_max"]), sc)
                    null, null_expected = null + len(back), null_expected + back.meta["expected_false"]
                if len(t):
                    j = int(np.argmax(t["snr"]))
                    if best is None or t["snr"][j] > best[1]["snr"]:
                        best = (fb, dict(zip(t.colnames, t[j])))
                    t["time_s"] = np.asarray(t["time_s"], float) + start
                    t["file"] = Path(path).name
                    t.meta.clear()
                    found.append(t)
                step = length - delay - 2 * c["max_width_s"]
                total += min(step, length)
                if length < 0.99 * c["chunk_s"]:
                    break
                start += step
        t = vstack(found) if found else Table(names=("dm", "time_s", "width_s", "snr"))
        if len(t):
            t.sort("snr", reverse=True)
            keep = []
            for i in range(len(t)):  # the same pulse seen in two overlapping pieces
                if not any(t["file"][i] == t["file"][j] and abs(t["time_s"][i] - t["time_s"][j]) < 0.05 for j in keep):
                    keep.append(i)
            t = t[keep]
        t.meta.update(status="candidates, not confirmed", data_kind="SYNTHETIC" if syn else "OBSERVATION")
        t.write(out.parent / "pulses.ecsv", overwrite=True)
        rec.metric(n_candidates=len(t), searched_s=total, expected_false=expected, reversed_candidates=null, reversed_expected=null_expected)
        if best:
            plots.save(plots.pulse(best[0], float(best[1]["dm"]), float(best[1]["time_s"]), title=f"Strongest candidate: DM {best[1]['dm']:.0f}, S/N {best[1]['snr']:.1f}"), out.parent / "pulse", ("png",))
            rec.metric(best={k: float(best[1][k]) for k in ("dm", "time_s", "width_s", "snr")})


def report(cfg: dict[str, Any], work: str | Path) -> None:
    work, syn = Path(work), cfg["mode"] == "synthetic"
    i, p = (read_json(work / x)["metrics"] for x in ("images/images.run.json", "pulses/pulses.run.json"))
    r = Report("Variables, transients and single pulses", syn)
    if "n_epochs" in i:
        r.add("Image series", f"{i['n_epochs']} epochs, {i['n_sources']} sources, {i['area_deg2']:.3f} deg²", n_epochs=i["n_epochs"], n_sources=i["n_sources"])
        r.add("Variable sources", f"{i['n_variable']} (false discovery rate {cfg['images']['false_discovery_rate']:g})", n_variable=i["n_variable"])
        r.add("Reduced chi-squared of the other sources", f"{i['median_eta']:.2f} (1 when the errors are right)", median_eta=i["median_eta"])
        r.add("Transient candidates", f"{i['n_transients']}; {i['transient_density_per_deg2']:.2g} per deg² per epoch (95 % interval {i['transient_density_95'][0]:.2g} to {i['transient_density_95'][1]:.2g})", n_transients=i["n_transients"])
        r.figures.append(("images/light_curves.png", "Light curves after alignment of the flux scale"))
        r.check("median reduced chi-squared", i["median_eta"], 0.6, 1.6, "A larger value points to flux-scale errors or underestimated noise.")
    if "n_candidates" in p:
        b = p.get("best")
        r.add("Single pulses", f"{p['n_candidates']} candidate(s) in {p['searched_s']:.0f} s; {p['expected_false']:.2g} expected from noise", n_candidates=p["n_candidates"])
        r.check("candidates in time-reversed data", p["reversed_candidates"], 0, float(poisson.ppf(0.999, p["reversed_expected"])), f"Noise alone gives {p['reversed_expected']:.2g} on average, and stays within this range in 999 of 1000 cases. From the first piece of every file. A dispersed pulse does not fit there, so all of these are false. When this fails, interference makes candidates.")
        if b:
            r.add("Strongest candidate", f"DM {b['dm']:.0f} pc/cm³, width {b['width_s'] * 1e3:.1f} ms, S/N {b['snr']:.1f}", best=b)
            r.figures.append(("pulses/pulse.png", "Dedispersed pulse of the strongest candidate"))
    if syn:
        r.check("variable found", i["true_variable_found"], 1, 1)
        r.check("false variables", i["false_variables"], 0, 1)
        r.check("modulation index against truth", i["modulation_ratio"], 0.85, 1.15)
        r.check("flux scales, scatter after alignment", i["scale_scatter"], 0, 0.01, "7 % before alignment.")
        r.check("transient found", i["true_transient_found"], 1, 1)
        r.check("false transients", i["false_transients"], 0, 0)
        r.check("pulse candidates", p["n_candidates"], 1, 1, "One pulse was injected, together with two kinds of interference.")
        if p.get("best"):
            r.check("DM error", abs(p["best"]["dm"] - PULSE["dm"]), 0, 10)
            r.check("recovered part of the S/N", p["best"]["snr"] / PULSE["snr"], 0.6, 1.1)
    r.limits += ["Candidates are not confirmed detections. Look for artefacts near bright sources, check neighbouring beams, and look at the visibilities.", "Interstellar scintillation makes compact sources vary at low frequencies without any change in the source.",
                 "The single-pulse search has no acceleration or spectral-index search, and drops pulses wider than pulses.max_width_s."]
    r.write(work)
