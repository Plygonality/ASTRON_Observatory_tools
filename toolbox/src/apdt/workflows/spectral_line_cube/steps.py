"""Steps of the spectral-line workflow: acquire, subtract continuum, moments, measure, report."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
from astropy.coordinates import SkyCoord

from apdt.core import units as U
from apdt.core.errors import InvalidDataError
from apdt.core.image import Beam, read_image
from apdt.core.provenance import RunRecord
from apdt.core.simulate import convolve, noise_image, rotating_disc
from apdt.spectral import cube as C
from apdt.spectral import linefit, physical, pv
from apdt.visualisation import plots
from apdt.workflows.common import Report, read_json, write_json

TRUTH = {"flux_jy_kms": 30.0, "v_sys": 1420.0, "pa_deg": 40.0, "inclination_deg": 60.0, "v_rot": 170.0}


def acquire(cfg: dict[str, Any], out: str | Path) -> None:
    out, d = Path(out), cfg["data"]
    syn = cfg["mode"] == "synthetic"
    with RunRecord("acquire", out.parent, {**d, "seed": cfg["seed"]}, syn) as rec:
        if syn:
            path = simulate(out.parent / "cube.fits", cfg["seed"], cfg["line"]["rest_freq_hz"])
        elif d["cube"]:
            path = Path(d["cube"]).resolve()
        elif d["alma_mous"]:
            from apdt.data_access import radio, retrieve

            files = radio.alma_files(d["alma_mous"])
            single = np.array([bool(re.search(d["alma_pattern"], str(x).rsplit("/", 1)[-1])) for x in files["access_url"]], bool)
            if single.any():  # download only what is needed
                files = files[single]
            if single.sum() > 1:
                raise InvalidDataError(f"data.alma_pattern matches {single.sum()} files. Make it more specific, for example with a spectral window: {[str(x).rsplit('/', 1)[-1] for x in files['access_url']][:10]}")
            got = radio.alma_download(files, out.parent / "archive")
            got.raise_on_failure()
            paths = [Path(r.path) for r in got.done]
            paths += [q for p in paths if p.suffix in (".tar", ".tgz") for q in retrieve.extract_tar(p, out.parent / "archive" / p.stem)]
            hits = sorted(p for p in paths if re.search(d["alma_pattern"], p.name))
            if len(hits) != 1:
                raise InvalidDataError(f"data.alma_pattern matches {len(hits)} files: {[p.name for p in hits][:10]}. Make it more specific. FITS files here: {[p.name for p in paths if 'fits' in p.name][:20]}")
            path = hits[0]
        elif d["apertif_target"]:
            from apdt.data_access import apertif, retrieve

            if d["apertif_velocity_km_s"] is None:
                raise InvalidDataError("Set data.apertif_velocity_km_s: every Apertif beam has four cubes, and the velocity decides which one has the line.")
            row = apertif.hi_cube(tuple(d["apertif_target"]) if isinstance(d["apertif_target"], list) else d["apertif_target"], d["apertif_velocity_km_s"],
                                  radius_deg=d["apertif_radius_deg"], release=d["apertif_release"])
            rec.metric(obsid=str(row["obsid"]), beam=int(row["beam_number"]), cube=int(row["cube_key"]), cube_quality=str(row["cube_qual"]))
            # The files have the same name for every beam
            path = Path(retrieve.fetch(str(row["accref"]), out.parent / "archive" / f"{row['obsid']}_B{int(row['beam_number']):03d}", archive="apertif").path)
        else:
            raise InvalidDataError("Set data.cube, data.apertif_target or data.alma_mous.")
        c = read_image(path)
        c.require_freq()
        c.require_beam()
        if not c.is_cube:
            raise InvalidDataError(f"{path} is an image, not a cube.")
        write_json(out.parent / "input.json", {"cube": str(Path(path).resolve())})
        rec.add_input(path)
        rec.metric(shape=list(c.data.shape), beam=[c.beam.maj, c.beam.min, c.beam.pa], freq_hz=[float(c.freq.min()), float(c.freq.max())])


def simulate(path: Path, seed: int, rest: float) -> Path:
    v = TRUTH["v_sys"] + 7.7 * (np.arange(90) - 44.5)
    img = noise_image(187.3, 41.2, 160, 6.0, Beam(28.0, 22.0, 15.0), 1.2e-3, rest * (1 - v * 1e3 / U.C), seed)
    disc = rotating_disc(img, v, TRUTH["flux_jy_kms"], 45.0, TRUTH["v_rot"], TRUTH["v_sys"], TRUTH["inclination_deg"], TRUTH["pa_deg"], 10.0, 25.0)
    cont = np.zeros(img.data.shape[1:])
    cont[60, 45], cont[84, 79], cont[120, 110] = 0.15, 0.03, 0.05
    x = (img.freq - img.freq.mean()) / img.freq.mean()
    img.data = (img.data + disc + convolve(cont, img)[None] * (1 - 0.8 * x[:, None, None] * 5)).astype(np.float32)
    img.header["RESTFRQ"] = rest
    return img.write(path, "rotating disc, three continuum sources, noise")


def _expand(ch: np.ndarray, n: int) -> np.ndarray:
    return np.convolve(ch.astype(int), np.ones(2 * n + 1, int), "same") > 0


def subtract_continuum(cfg: dict[str, Any], acquired: str | Path, out: str | Path) -> None:
    """Give the cube one beam, find the line channels, and fit the continuum to the other channels only."""
    out, p, ln = Path(out), cfg["processing"], cfg["line"]
    syn = cfg["mode"] == "synthetic"
    with RunRecord("contsub", out.parent, {**p, **ln}, syn) as rec:
        c = C.to_common_beam(read_image(read_json(Path(acquired).parent / "input.json")["cube"]))
        v = C.velocity(c, ln["rest_freq_hz"])
        if ln["velocity_range_kms"]:
            lo, hi = sorted(ln["velocity_range_kms"])
            ch = (v >= lo) & (v <= hi)
            if not ch.any():
                raise InvalidDataError(f"The cube covers {v.min():.0f} to {v.max():.0f} km/s, outside velocity_range_kms.")
        else:
            ch = None
        cont = None
        if p["continuum_order"] is None:
            line, m = c, None
        elif ch is not None:
            if ch.mean() > 0.8:
                raise InvalidDataError("Less than 20 % of the channels are free of line emission; the continuum cannot be fitted reliably.")
            line, cont = C.contsub(c, ch, p["continuum_order"])
        else:
            line, cont, m = C.contsub_auto(c, p["continuum_order"], max(5.0, p["mask_sigma"]))
        if ch is None:
            m = C.source_mask(line, p["mask_sigma"], reliability=p["mask_reliability"])[1] if m is None else m
            ch = m.any((1, 2))
            if not ch.any():
                raise InvalidDataError("No line emission was found. Set line.velocity_range_kms, or lower processing.mask_sigma.")
        if cont is not None:
            cont.write(out.parent / "continuum.fits")
        line.header["RESTFRQ"] = ln["rest_freq_hz"]
        line.write(out.parent / "line.fits", "continuum subtracted")
        noise = C.noise_model(line)
        rms = noise.channel
        rec.metric(line_channels=int(ch.sum()), line_velocity_kms=[float(v[ch].min()), float(v[ch].max())], median_channel_rms_jy=float(np.nanmedian(rms)), rms_line_free=float(np.nanmedian(rms[~ch])), channel_width_kms=float(np.median(np.abs(np.diff(v)))),
                   noise_edge_to_center=1.0 if noise.pattern is None else float(np.nanpercentile(noise.pattern, 98) / np.nanpercentile(noise.pattern, 2)))
        rec.add_output(out.parent / "line.fits")


def moments(cfg: dict[str, Any], cube: str | Path, out: str | Path) -> None:
    out, p, rest = Path(out), cfg["processing"], cfg["line"]["rest_freq_hz"]
    with RunRecord("moments", out.parent, p, cfg["mode"] == "synthetic") as rec:
        c = read_image(cube)
        noise = C.noise_model(c)
        lab, m = C.source_mask(c, p["mask_sigma"], reliability=p["mask_reliability"], rms=noise)
        if not m.any():
            raise InvalidDataError("No emission is more significant than the strongest negative peak.")
        c.replace(data=m.astype(np.float32), unit="").write(out.parent / "mask.fits")
        mo = C.moments(c, rest, m, noise, noise_correlation=p["noise_correlation"])
        mo.write(out.parent / "map")
        rec.metric(n_regions=int(lab.max()), voxels=int(m.sum()), channels=int(m.any((1, 2)).sum()), noise_outer_over_inner=C.noise_balance(c, noise))
        plots.save(plots.image(mo.m0, title="Integrated intensity", stretch="linear", label=mo.m0.unit), out.parent / "moment0", ("png",))
        good = np.asarray(mo.m1.data)[np.isfinite(mo.m1.data)]
        plots.save(plots.image(mo.m1, title="Velocity field", diverging=True, center_value=float(np.median(good)), label="Velocity (km/s)"), out.parent / "moment1", ("png",))
        rec.add_output(out.parent / "mask.fits")


def kinematic_axis(m1, m0: np.ndarray, e0: np.ndarray, min_snr: float = 5.0) -> tuple[SkyCoord, float]:
    """Flux-weighted centre, and position angle of the receding side, of the brightest connected region in the map.

    Fits the velocity field of a disc with a flat rotation curve, ``v = v0 + A cos(angle - PA)``, rounded off within half a beam of the centre. Outer clouds are left out, because their long
    lever arm would dominate the fit. Beam smearing and motion along a bar can still turn the result by about ten degrees.
    """
    from scipy.ndimage import label

    v = np.asarray(m1.data, float)
    lab, n = label(np.isfinite(v) & (m0 > min_snr * e0))
    if n == 0 or (ok := lab == 1 + np.argmax(np.bincount(lab.ravel(), np.nan_to_num(m0).ravel())[1:])).sum() < 10:
        raise InvalidDataError("Too few pixels with a velocity to find the kinematic axis.")
    yy, xx = np.nonzero(ok)
    w = m0[ok]
    cen = m1.wcs.pixel_to_world(np.average(xx, weights=w), np.average(yy, weights=w))
    off = cen.spherical_offsets_to(m1.wcs.pixel_to_world(xx, yy))
    e, n = off[0].arcsec, off[1].arcsec
    r = np.sqrt(e**2 + n**2 + (m1.beam.maj / 2) ** 2)
    A = np.stack([e / r, n / r, np.ones(len(xx))], 1) * np.sqrt(w)[:, None]
    g = np.linalg.lstsq(A, v[ok] * np.sqrt(w), rcond=None)[0]
    return cen, float(np.degrees(np.arctan2(g[0], g[1])) % 360)


def measure(cfg: dict[str, Any], cube: str | Path, mask: str | Path, out: str | Path) -> None:
    """Global profile, line width, mass, and a position-velocity slice.

    The profile sums all pixels where the mask has emission in any channel, over the same area in every channel. This leaves out no faint emission within the area and has no bias from the mask's edge in velocity.
    """
    out, p, ln = Path(out), cfg["processing"], cfg["line"]
    syn = cfg["mode"] == "synthetic"
    with RunRecord("measure", out.parent, {**p, **ln}, syn) as rec:
        c = read_image(cube)
        m = np.asarray(read_image(mask).data) > 0
        v, reg, ch = C.velocity(c, ln["rest_freq_hz"]), m.any(0), _expand(m.any((1, 2)), 2)
        s, e = C.spectrum(c, reg)
        dv, df = np.abs(C.channel_widths(v)), np.abs(C.channel_widths(c.freq))
        nc = p["noise_correlation"]
        flux, e_flux = float(np.sum((s * dv)[ch])), float(np.sqrt(nc * np.sum(((e * dv)[ch]) ** 2)))
        rec.metric(free_channels=int((~ch).sum()))
        if (~ch).sum() >= 10:
            rec.metric(baseline_over_error=float(np.mean(s[~ch]) / np.median(e[~ch])))
        rec.metric(flux_jy_kms=flux, e_flux_jy_kms=e_flux, area_beams=float(reg.sum() / c.pixels_per_beam))
        try:
            w50, vsys = physical.line_width(v[ch], s[ch], 0.5)
            w20, _ = physical.line_width(v[ch], s[ch], 0.2)
            rng, sim = np.random.default_rng(cfg["seed"]), []
            for _ in range(300):  # noise added to the observed profile once more: a slightly generous estimate of the errors
                try:
                    y = s[ch] + e[ch] * rng.normal(size=int(ch.sum()))
                    sim.append((*physical.line_width(v[ch], y, 0.5), physical.line_width(v[ch], y, 0.2)[0]))
                except InvalidDataError:
                    continue
            err = 1.4826 * np.median(np.abs(np.array(sim) - np.median(sim, 0)), 0) if len(sim) > 100 else np.full(3, np.nan)
            rec.metric(w50_kms=w50, w20_kms=w20, v_sys_kms=vsys, e_w50_kms=float(err[0]), e_v_sys_kms=float(err[1]), e_w20_kms=float(err[2]))
        except InvalidDataError as exc:
            rec.metric(width_note=str(exc))
        f = linefit.fit_spectrum(v, s, np.maximum(e, 1e-30), p["fit_components"], noise_correlation=nc)
        rec.metric(gaussians=int(f["n"]))
        if ln["distance_mpc"]:
            if ln["name"].upper() == "HI":
                k = physical.hi_mass(1.0, ln["distance_mpc"])
                rec.metric(hi_mass_msun=float(k * np.sum((s * df)[ch])), e_hi_mass_msun=float(k * np.sqrt(nc * np.sum(((e * df)[ch]) ** 2))))
            elif ln["name"].upper().startswith("CO"):
                lum = physical.line_luminosity(flux, float(c.freq.mean()) / 1e9, ln["distance_mpc"], ln["redshift"])
                rec.metric(l_co_prime=float(lum), molecular_mass_msun=float(physical.molecular_mass(lum, ln["alpha_co"], ln["r_j1"])))
        m0 = read_image(Path(mask).with_name("map_m0.fits"))
        m1 = read_image(Path(mask).with_name("map_m1.fits"))
        if ln["name"].upper() == "HI":
            rec.metric(peak_column_density_cm2=float(np.nanmax(physical.hi_column_density(m0.data, c.beam, ln["redshift"]))))
        cen, pa = kinematic_axis(m1, np.asarray(m0.data, float), np.asarray(read_image(Path(mask).with_name("map_m0_error.fits")).data, float))
        pa = pa if p["pv_pa_deg"] is None else p["pv_pa_deg"]
        yy, xx = np.nonzero(reg)
        length = 1.3 * float(np.hypot(np.ptp(yy), np.ptp(xx)) * c.pixel_scale[0])
        sl = pv.pv_slice(c, pv.path_from_center(cen, pa, min(length, 0.95 * min(c.data.shape[1:]) * c.pixel_scale[0])), p["pv_width_arcsec"] or c.beam.maj, ln["rest_freq_hz"])
        sl.write(out.parent / "pv.fits")
        rec.metric(center=[cen.ra.deg, cen.dec.deg], kinematic_pa_deg=pa)
        plots.save(plots.spectrum(v, s, e, {f"{f['n']} Gaussian{'s' if f['n'] != 1 else ''}": linefit.gaussians(v, np.asarray(f["p"]))} if f["n"] else None, title=f"{ln['name']} profile", synthetic=syn), out.parent / "profile", ("png",))
        plots.save(plots.pv(sl, f"Position-velocity slice, position angle {pa:.0f}°"), out.parent / "pv", ("png",))


def report(cfg: dict[str, Any], work: str | Path) -> None:
    work, syn, ln = Path(work), cfg["mode"] == "synthetic", cfg["line"]
    c, mo, m = (read_json(work / p)["metrics"] for p in ("line/contsub.run.json", "moments/moments.run.json", "measure/measure.run.json"))
    r = Report(f"{ln['name']} cube analysis", syn)
    r.add("Channel noise", f"{c['median_channel_rms_jy'] * 1e3:.2f} mJy/beam in {c['channel_width_kms']:.2f} km/s" + (f"; {c['noise_edge_to_center']:.1f} times more in the noisiest part of the field than in the quietest" if c["noise_edge_to_center"] > 1.3 else ""))
    r.add("Line channels", f"{c['line_channels']} ({c['line_velocity_kms'][0]:.0f} to {c['line_velocity_kms'][1]:.0f} km/s)")
    r.add("Integrated flux", f"{m['flux_jy_kms']:.2f} ± {m['e_flux_jy_kms']:.2f} Jy km/s", flux_jy_kms=m["flux_jy_kms"], e_flux_jy_kms=m["e_flux_jy_kms"])
    if "w50_kms" in m:
        r.add("Width at 50 % and 20 %", f"{m['w50_kms']:.0f} ± {m['e_w50_kms']:.0f} and {m['w20_kms']:.0f} ± {m['e_w20_kms']:.0f} km/s", w50_kms=m["w50_kms"], w20_kms=m["w20_kms"])
        r.add("Systemic velocity", f"{m['v_sys_kms']:.1f} ± {m['e_v_sys_kms']:.1f} km/s (radio convention, frame of the cube)", v_sys_kms=m["v_sys_kms"])
    if "hi_mass_msun" in m:
        r.add("HI mass", f"({m['hi_mass_msun'] / 1e9:.2f} ± {m['e_hi_mass_msun'] / 1e9:.2f}) × 10⁹ solar masses at {ln['distance_mpc']} Mpc", hi_mass_msun=m["hi_mass_msun"])
    if "molecular_mass_msun" in m:
        r.add("Molecular gas mass", f"{m['molecular_mass_msun']:.3g} solar masses with α_CO = {ln['alpha_co']}", molecular_mass_msun=m["molecular_mass_msun"])
    if "peak_column_density_cm2" in m:
        r.add("Peak column density", f"{m['peak_column_density_cm2']:.2e} cm⁻² (averaged over the beam)", peak_column_density_cm2=m["peak_column_density_cm2"])
    r.add("Kinematic position angle", f"{m['kinematic_pa_deg']:.0f}° (receding side)", kinematic_pa_deg=m["kinematic_pa_deg"])
    if syn:
        r.check("flux error (sigma)", abs(m["flux_jy_kms"] - TRUTH["flux_jy_kms"]) / m["e_flux_jy_kms"], 0, 3)
        r.check("HI mass against truth", m["hi_mass_msun"] / physical.hi_mass_velocity(TRUTH["flux_jy_kms"], ln["distance_mpc"]), 0.9, 1.1)
        r.check("systemic velocity error (sigma)", abs(m["v_sys_kms"] - TRUTH["v_sys"]) / m["e_v_sys_kms"], 0, 3)
        r.check("position angle error (degrees)", abs((m["kinematic_pa_deg"] - TRUTH["pa_deg"] + 180) % 360 - 180), 0, 5)
    r.check("noise in line channels against line-free channels", c["median_channel_rms_jy"] / c["rms_line_free"], 0.9, 1.15, "A larger value points to continuum residuals or a bad fit.")
    r.check("noise in the outer third of the field over the inner third, in units of the noise model", mo["noise_outer_over_inner"], 0.85, 1.15, "Measured from the negative values, which contain no emission. A larger value means that noise at the edge can be taken for emission.")
    if "width_note" in m:
        r.not_run("line width and systemic velocity", m["width_note"])
    name = "mean of the profile outside the line, over the error of one channel"
    if "baseline_over_error" not in m:
        r.not_run(name, f"Only {m['free_channels']} channels are free of emission; at least 10 are needed. Look at the mask: noise may have been taken for emission.")
    else:
        r.check(name, m["baseline_over_error"], -0.5, 0.5, "A profile that is not zero outside the line means that noise or continuum was taken for emission.")
    r.figures += [("moments/moment0.png", "Integrated intensity"), ("moments/moment1.png", "Intensity-weighted velocity"), ("measure/profile.png", "Global profile with its 1σ band"), ("measure/pv.png", "Slice along the kinematic major axis")]
    r.limits += ["Flux errors contain noise only. Add the flux-scale error, usually 5 to 10 %.", "The cube must be corrected for the primary beam before fluxes and masses are used.",
                 "Emission below the mask's sensitivity and structure larger than the shortest baselines can see are missing from the flux.", "HI masses assume optically thin gas.",
                 "The kinematic position angle has no error estimate. Beam smearing and motion along a bar can turn it by about ten degrees."]
    r.write(work)
