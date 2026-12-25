"""Steps of the Faraday workflow: acquire, leakage, synthesis, catalogue, report."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from astropy import units as u
from astropy.table import Table

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import Beam, RadioImage, read_image, write_planes
from achird_radio.core.provenance import RunRecord
from achird_radio.core.simulate import convolve, noise_image
from achird_radio.core.units import C as LIGHT
from achird_radio.polarimetry import leakage as L
from achird_radio.polarimetry import qufit, rmsynth
from achird_radio.source_finding import catalog as cats
from achird_radio.source_finding import gaussfit
from achird_radio.spectral.cube import channel_rms
from achird_radio.visualisation import plots
from achird_radio.workflows.common import Report, read_json, write_json


def acquire(cfg: dict[str, Any], out: str | Path) -> None:
    out, d = Path(out), cfg["data"]
    syn = cfg["mode"] == "synthetic"
    with RunRecord("acquire", out.parent, {**d, "seed": cfg["seed"]}, syn) as rec:
        paths = simulate(out.parent.resolve(), cfg["seed"]) if syn else {k: str(Path(v).resolve()) if v else None for k, v in d.items()}
        if not (paths["q_cube"] and paths["u_cube"]):
            raise InvalidDataError("Set data.q_cube and data.u_cube.")
        q, uu = read_image(paths["q_cube"]), read_image(paths["u_cube"])
        if q.data.shape != uu.data.shape or not np.allclose(q.freq, uu.freq):
            raise InvalidDataError("The Q and U cubes differ in shape or frequency.")
        if not paths["catalog"]:
            if not paths["i_image"]:
                raise InvalidDataError("Set data.i_image or data.catalog.")
            i = read_image(paths["i_image"])
            i = i.replace(data=np.nanmean(i.data, 0), freq=np.array([i.freq.mean()]), beams=None) if i.is_cube else i
            cats.write_catalog(gaussfit.find_sources(i), out.parent / "sources.ecsv")
            paths["catalog"] = str((out.parent / "sources.ecsv").resolve())
        write_json(out.parent / "input.json", paths)
        for k in ("i_image", "q_cube", "u_cube"):
            if paths[k]:
                rec.add_input(paths[k])
        s = rmsynth.setup(q.freq)
        rec.metric(setup=s.describe, rmsf_fwhm=s.fwhm, n_channels=len(q.freq), shape=list(q.data.shape))


def simulate(dest: Path, seed: int) -> dict[str, Any]:
    """Sixteen compact sources, 120 to 168 MHz in 240 channels. Seven are polarised by a few per cent. Q and U contain 0.8 % and -0.5 % of Stokes I as leakage."""
    r = np.random.default_rng(seed)
    f = 120e6 + 2e5 * np.arange(240)
    b, n = Beam(20.0, 20.0, 0.0), 112
    i, q, uu = (noise_image(200.0, 55.0, n, 5.0, b, s, f, seed + k) for k, s in enumerate((1.5e-3, 1.0e-3, 1.0e-3)))
    yy, xx = (a.ravel() * 26 + 17 + r.integers(-3, 4, 16) for a in np.mgrid[:4, :4])
    flux = np.exp(r.uniform(np.log(0.3), np.log(3), 16))
    pol = np.zeros(16)
    pol[r.permutation(16)[:7]] = r.uniform(0.01, 0.05, 7)
    rm, chi = r.choice([-1, 1], 16) * r.uniform(8, 80, 16), r.uniform(0, np.pi, 16)
    pol = np.where(pol > 0, np.maximum(pol, 4e-3 / flux), 0)  # at least 60 sigma in total: easy to see
    lam2 = (LIGHT / f) ** 2
    m = np.zeros((3, len(f), n, n))
    for k in range(16):
        s = flux[k] * (f / 144e6) ** -0.7
        p = pol[k] * s * np.exp(2j * (chi[k] + rm[k] * lam2))
        m[0, :, yy[k], xx[k]] += s
        m[1, :, yy[k], xx[k]] += p.real + 0.008 * s
        m[2, :, yy[k], xx[k]] += p.imag - 0.005 * s
    for img, x, name in ((i, m[0], "i"), (q, m[1], "q"), (uu, m[2], "u")):
        img.data = (img.data + convolve(x, img)).astype(np.float32)
        img.stokes = name.upper()
        img.write(dest / f"{name}.fits")
    ra, dec = i.wcs.pixel_to_world_values(xx, yy)
    Table({"ra": ra, "dec": dec, "flux": flux, "fraction": pol, "rm": np.where(pol > 0, rm, np.nan)}, meta={"data_kind": "SYNTHETIC"}).write(dest / "truth.ecsv", overwrite=True)
    return {"i_image": str(dest / "i.fits"), "q_cube": str(dest / "q.fits"), "u_cube": str(dest / "u.fits"), "catalog": None, "truth": str(dest / "truth.ecsv")}


def _at(img: RadioImage, t: Table) -> np.ndarray:
    """Values at the source positions, shape (source, channel), read one channel at a time."""
    return _pixels(img, *(np.rint(a).astype(int) for a in img.wcs.world_to_pixel_values(np.asarray(t["ra"], float), np.asarray(t["dec"], float))))


def _pixels(img: RadioImage, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    ny, nx = img.data.shape[-2:]
    ok = (x >= 0) & (x < nx) & (y >= 0) & (y < ny)
    out = np.full((len(x), len(img.data) if img.is_cube else 1), np.nan)
    for k in range(out.shape[1]):
        out[ok, k] = (img.data[k] if img.is_cube else img.data)[y[ok], x[ok]]
    return out


def empty_positions(img: RadioImage, t: Table, n: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Up to ``n`` random valid pixels that are more than three beams from every source in ``t``."""
    from scipy.ndimage import distance_transform_edt

    free = np.isfinite(np.asarray(img.data[len(img.data) // 2]))
    valid = free.copy()
    x, y = (np.rint(a).astype(int) for a in img.wcs.world_to_pixel_values(np.asarray(t["ra"], float), np.asarray(t["dec"], float)))
    ok = (x >= 0) & (x < free.shape[1]) & (y >= 0) & (y < free.shape[0])
    if ok.any():
        source = np.ones(free.shape, bool)
        source[y[ok], x[ok]] = False
        free &= distance_transform_edt(source) > 3 * img.require_beam().maj / np.sqrt(img.pixel_area)
    yy, xx = np.nonzero(free & valid)
    k = np.random.default_rng(seed).permutation(len(xx))[:n]
    return xx[k], yy[k]


def leakage(cfg: dict[str, Any], acquired: str | Path, out: str | Path) -> None:
    """Measure leakage at the brightest sources and subtract it from the cubes, one channel at a time."""
    out, p = Path(out), cfg["polarisation"]
    syn = cfg["mode"] == "synthetic"
    paths = read_json(Path(acquired).parent / "input.json")
    with RunRecord("leakage", out.parent, p, syn) as rec:
        q, uu = read_image(paths["q_cube"]), read_image(paths["u_cube"])
        res = dict(paths)
        if p["correct_leakage"]:
            if not paths["i_image"]:
                raise InvalidDataError("Leakage correction needs data.i_image; or set polarisation.correct_leakage to false.")
            i, t = read_image(paths["i_image"]), cats.read_catalog(paths["catalog"])
            t = t[np.asarray(t["peak_flux"]) > p["leakage_min_snr"] * np.asarray(t["rms"])]
            si = _at(i, t)
            if si.shape[1] == 1:  # an image: scale with the usual spectral index
                si = si * (q.freq / i.require_freq().mean()) ** -0.7
            lk = L.measure(si, _at(q, t), _at(uu, t), channel_rms(q))
            if p["leakage_order"] is not None:
                lk = lk.smooth(q.freq, p["leakage_order"])
            for img, frac, name in ((q, lk.q, "q"), (uu, lk.u, "u")):
                plane = (lambda k: np.asarray(i.data[k])) if i.is_cube else (lambda k: np.asarray(i.data) * (q.freq[k] / i.freq.mean()) ** -0.7)  # noqa: B023
                res[f"{name}_cube"] = str(write_planes(out.parent / f"{name}.fits", img, (np.asarray(img.data[k]) - frac[k] * plane(k) for k in range(len(img.data))), "leakage subtracted").resolve())
            rec.metric(n_sources=lk.n_sources, leakage_q=float(np.nanmedian(lk.q)), leakage_u=float(np.nanmedian(lk.u)), leakage_error=float(np.nanmedian(np.hypot(lk.e_q, lk.e_u))))
        write_json(out.parent / "input.json", res)


def synthesis(cfg: dict[str, Any], corrected: str | Path, out: str | Path) -> None:
    out, p = Path(out), cfg["polarisation"]
    paths = read_json(Path(corrected).parent / "input.json")
    with RunRecord("synthesis", out.parent, p, cfg["mode"] == "synthetic") as rec:
        made = rmsynth.synthesize_cubes(paths["q_cube"], paths["u_cube"], out.parent / "map", phi_max=p["phi_max"], clean_sigma=p["clean_sigma"], min_snr=p["min_snr"])
        write_json(out.parent / "input.json", {k: str(Path(v).resolve()) for k, v in made.items()})
        for v in made.values():
            rec.add_output(v)


def _stokes_i(paths: dict[str, Any], t: Table, freq: np.ndarray) -> np.ndarray:
    """Smooth Stokes I spectrum of every source: a curved power law through the Stokes I cube, or S ~ nu^-0.7 when there is only an image."""
    x = np.log(freq / freq.mean())
    flux = np.asarray(t["peak_flux"], float)
    if paths["i_image"]:
        i = read_image(paths["i_image"])
        if i.is_cube and len(i.data) == len(freq):
            v = _at(i, t)
            with np.errstate(invalid="ignore", divide="ignore"):
                good = np.isfinite(v) & (v > 0)
                return np.array([np.exp(np.polyval(np.polyfit(x[g], np.log(y[g]), 2, w=y[g]), x)) if g.sum() > 10 else f * np.exp(-0.7 * x) for y, g, f in zip(v, good, flux)])
    return flux[:, None] * np.exp(-0.7 * x)


def catalogue(cfg: dict[str, Any], synth: str | Path, corrected: str | Path, out: str | Path) -> None:
    """Polarisation of every catalogued source: the strongest peak of its cleaned Faraday spectrum outside the leakage window, and a QU fit."""
    out, p = Path(out), cfg["polarisation"]
    syn = cfg["mode"] == "synthetic"
    paths = read_json(Path(corrected).parent / "input.json")
    with RunRecord("catalogue", out.parent, p, syn) as rec:
        t = cats.read_catalog(paths["catalog"])
        q, uu = read_image(paths["q_cube"]), read_image(paths["u_cube"])
        sq, su = channel_rms(q), channel_rms(uu)
        w = np.where((sq > 0) & (su > 0), 2 / (sq**2 + su**2), 0)
        s = rmsynth.setup(q.freq, w)
        phi = rmsynth.phi_axis(s, p["phi_max"], 15)  # RM-CLEAN puts components on this grid, so a coarse one limits the accuracy of bright sources
        noise = rmsynth.fdf_noise(np.sqrt((sq**2 + su**2) / 2), w)
        vq, vu = _at(q, t), _at(uu, t)
        fdf = rmsynth.synthesize(np.nan_to_num(vq).T, np.nan_to_num(vu).T, s, phi)
        cl = rmsynth.clean(fdf, s, phi, p["clean_sigma"] * noise).fdf
        window = np.abs(phi) > p["leakage_exclude_rad_m2"]
        pk = rmsynth.peaks(np.where(window[:, None], cl, 0), s, phi, noise, p["min_snr"])
        stokes_i = _stokes_i(paths, t, q.freq)
        rows, examples = [], {}
        for k in range(len(t)):
            if not np.isfinite(pk.rm[k]) or pk.snr[k] < p["min_snr"]:
                continue
            row = {"source_id": t["source_id"][k], "ra": float(t["ra"][k]), "dec": float(t["dec"][k]), "stokes_i": float(t["peak_flux"][k]), "p": float(pk.p[k]), "e_p": float(noise), "snr": float(pk.snr[k]), "rm": float(pk.rm[k]), "e_rm": float(pk.e_rm[k]),
                   "fraction": float(pk.p[k] / t["peak_flux"][k]), "qu_components": -1, "qu_rm": np.nan, "qu_model": ""}
            if p["qu_fit"]:
                ref = stokes_i[k] / np.mean(stokes_i[k])  # without this the spectral index would look like a second component
                best = qufit.fit(vq[k] / ref, vu[k] / ref, np.sqrt((sq**2 + su**2) / 2) / ref, q.freq)[0]
                row.update(qu_components=int(best.n), qu_model=best.kind, qu_rm=float(np.atleast_1d(best.rm)[0]) if best.n else np.nan)
            rows.append(row)
            if len(examples) < 3:
                examples[str(t["source_id"][k])] = cl[:, k]
        names = ("source_id", "ra", "dec", "stokes_i", "p", "e_p", "snr", "rm", "e_rm", "fraction", "qu_components", "qu_rm", "qu_model")
        cat = Table(rows=rows, names=names) if rows else Table(names=names, dtype=("U20", *["f8"] * 9, "i8", "f8", "U10"))
        for n, unit in {"ra": u.deg, "dec": u.deg, "stokes_i": u.Jy / u.beam, "p": u.Jy / u.beam, "e_p": u.Jy / u.beam, "rm": u.rad / u.m**2, "e_rm": u.rad / u.m**2, "qu_rm": u.rad / u.m**2}.items():
            cat[n].unit = unit
        cat.meta.update(data_kind="SYNTHETIC" if syn else "OBSERVATION", rmsf_fwhm=s.fwhm, leakage_exclude_rad_m2=p["leakage_exclude_rad_m2"], ionosphere="Not corrected here; the RMs contain the ionospheric rotation unless the cubes were corrected.")
        cat.write(out.parent / "polarised.ecsv", overwrite=True)
        rec.metric(n_sources=len(t), n_polarised=len(cat), fdf_noise_jy=float(noise), rmsf_fwhm=s.fwhm)
        # The same search at empty positions: the catalogue uses one noise value for the whole field, and this measures whether that holds
        ex, ey = empty_positions(q, t, 600, cfg["seed"])
        rec.metric(empty_positions=len(ex))
        if len(ex) >= 100:
            f = rmsynth.synthesize(np.nan_to_num(_pixels(q, ex, ey)).T, np.nan_to_num(_pixels(uu, ex, ey)).T, s, phi)
            level = np.sqrt(np.mean(np.abs(f[window]) ** 2, 0) / 2)
            r = np.hypot(ex - np.nanmean(ex), ey - np.nanmean(ey))
            lo, hi = np.percentile(r, [100 / 3, 200 / 3])
            rms = lambda k: float(np.sqrt(np.mean(level[k] ** 2)))  # noqa: E731
            rec.metric(empty_noise_ratio=rms(slice(None)) / float(noise), empty_outer_over_inner=rms(r >= hi) / rms(r <= lo), empty_detections=int((np.abs(f[window]).max(0) >= p["min_snr"] * noise).sum()))
        if examples:
            plots.save(plots.faraday(phi, examples, p["min_snr"] * noise, title="Faraday spectra of polarised sources", synthetic=syn), out.parent / "faraday", ("png",))
        if paths.get("truth"):
            tr = Table.read(paths["truth"])
            pol = tr[np.isfinite(tr["rm"])]
            if len(cat):
                j, sep, _ = cats.coords(pol).match_to_catalog_sky(cats.coords(cat))
                ok = sep.arcsec < 5
                pull = (np.asarray(cat["rm"])[j[ok]] - np.asarray(pol["rm"])[ok]) / np.asarray(cat["e_rm"])[j[ok]]
                rec.metric(true_polarised=len(pol), recovered=int(ok.sum()), false=len(cat) - int(ok.sum()), rm_pull_median=float(np.median(np.abs(pull))), rm_max_error=float(np.abs(np.asarray(cat["rm"])[j[ok]] - np.asarray(pol["rm"])[ok]).max()),
                           fraction_ratio=float(np.median(np.asarray(cat["fraction"])[j[ok]] / np.asarray(pol["fraction"])[ok])))


def report(cfg: dict[str, Any], work: str | Path) -> None:
    work, syn = Path(work), cfg["mode"] == "synthetic"
    a, lk, c = (read_json(work / p)["metrics"] for p in ("data/acquire.run.json", "corrected/leakage.run.json", "catalogue/catalogue.run.json"))
    r = Report("Faraday tomography", syn)
    r.add("RMSF width", f"{c['rmsf_fwhm']:.2f} rad/m²", rmsf_fwhm=c["rmsf_fwhm"])
    r.add("Channels", str(a["n_channels"]))
    if "leakage_q" in lk:
        r.add("Leakage", f"{100 * lk['leakage_q']:+.2f} % in Q, {100 * lk['leakage_u']:+.2f} % in U (± {100 * lk['leakage_error']:.2f} %, from {lk['n_sources']} sources)", leakage_q=lk["leakage_q"], leakage_u=lk["leakage_u"])
    r.add("Noise in the Faraday spectrum", f"{c['fdf_noise_jy'] * 1e6:.0f} µJy/beam/RMSF", fdf_noise_jy=c["fdf_noise_jy"])
    r.add("Polarised sources", f"{c['n_polarised']} of {c['n_sources']}", n_polarised=c["n_polarised"])
    if syn:
        r.check("polarised sources recovered", c.get("recovered", 0) / c["true_polarised"], 1, 1, f"{c['true_polarised']} of the simulated sources are polarised.")
        r.check("false detections", c.get("false", 0), 0, 0)
        r.check("largest RM error (rad/m²)", c["rm_max_error"], 0, 0.02)
        r.check("RM pull, median", c["rm_pull_median"], 0.1, 1.5, "Size of the RM difference divided by its error; 0.67 when the errors are right. At a signal-to-noise ratio above about 500 leftover leakage exceeds the noise.")
        r.check("polarised fraction against truth", c["fraction_ratio"], 0.9, 1.1)
        r.check("leakage in Q", lk["leakage_q"], 0.006, 0.010, "True value 0.008.")
    if "empty_noise_ratio" in c:
        r.check("noise at empty positions against the predicted noise", c["empty_noise_ratio"], 0.85, 1.15, f"From {c['empty_positions']} positions without a source. The errors of the rotation measures and fractions scale with this noise, so this range keeps them right to 15 %.")
        r.check("noise at empty positions, outer third of the field over inner third", c["empty_outer_over_inner"], 0.85, 1.15, "The same tolerance of 15 %. The catalogue uses one noise value for the whole field. Cut out the centre, or use cubes that are not corrected for the primary beam, when this fails.")
        r.check("false detections expected in the catalogue, over the polarised sources", c["empty_detections"] / c["empty_positions"] * c["n_sources"] / max(1, c["n_polarised"]), 0, 0.05, f"{c['empty_detections']} of {c['empty_positions']} empty positions pass the detection limit.")
    else:
        r.not_run("noise and false detections at empty positions", f"Only {c['empty_positions']} positions are far enough from a source; at least 100 are needed.")
    if c["n_polarised"]:
        r.figures.append(("catalogue/faraday.png", "Cleaned Faraday spectra and the detection threshold"))
    r.limits += ["RMs include the ionosphere, usually 0.5 to 3 rad/m² at LOFAR's latitude, unless the cubes were corrected for it.", f"Sources with a true RM within {cfg['polarisation']['leakage_exclude_rad_m2']} rad/m² of zero are not in the catalogue, because leakage ends up there.",
                 "Structure in Faraday depth wider than about 1 rad/m² is invisible to LOFAR HBA."]
    r.write(work)
