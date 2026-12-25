"""Steps of the spectral-line workflow: acquire, subtract continuum, moments, measure, report."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
from astropy.coordinates import SkyCoord

from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import Beam, read_image
from achird_radio.core.provenance import RunRecord
from achird_radio.core.simulate import convolve, noise_image, rotating_disc
from achird_radio.imaging.mosaic import robust_rms
from achird_radio.spectral import cube as C
from achird_radio.spectral import linefit, physical, pv
from achird_radio.visualisation import plots
from achird_radio.workflows.common import Report, read_json, write_json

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
            from achird_radio.data_access import radio, retrieve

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
            from achird_radio.data_access import apertif, retrieve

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


def _with_rest(header, rest_hz: float):
    h = header.copy()
    h["RESTFRQ"] = rest_hz
    return h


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
        rec.metric(n_regions=int(lab.max()), voxels=int(m.sum()), channels=int(m.any((1, 2)).sum()))
        free = ~_expand(m.any((1, 2)), 2)
        if free.sum() >= 5:
            rec.metric(noise_outer_over_inner=C.noise_balance(c, noise, free))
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


def flux_again(cfg: dict[str, Any], channels: np.ndarray | None, order: int | None):
    """The flux measurement of this workflow as one function: continuum, noise, mask, sum."""
    p, rest = cfg["processing"], cfg["line"]["rest_freq_hz"]

    def run(c) -> float | None:
        if order is not None:
            c = C.contsub(c, channels, order)[0] if channels is not None else C.contsub_auto(c, order, max(5.0, p["mask_sigma"]), n_iter=2, sample=300_000)[0]
        noise = C.noise_model(c)
        m = C.source_mask(c, p["mask_sigma"], reliability=p["mask_reliability"], rms=noise, sample=300_000)[1]
        if not m.any():
            return None
        ch = _expand(m.any((1, 2)), 2)
        return float(np.sum((C.spectrum(c, m.any(0), noise)[0] * np.abs(C.channel_widths(C.velocity(c, rest))))[ch]))

    return run


def _outside(c, region: np.ndarray) -> np.ndarray:
    """Valid pixels more than half a beam away from the emission."""
    from scipy.ndimage import distance_transform_edt

    return (np.isfinite(np.asarray(c.data)).mean(0) > 0.5) & (distance_transform_edt(~region) > 0.5 * c.beam.maj / np.sqrt(c.pixel_area))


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
        noise = C.noise_model(c)
        s, e = C.spectrum(c, reg, noise)
        dv, df = np.abs(C.channel_widths(v)), np.abs(C.channel_widths(c.freq))
        nc = p["noise_correlation"]
        flux, e_flux = float(np.sum((s * dv)[ch])), float(np.sqrt(nc * np.sum(((e * dv)[ch]) ** 2)))
        rec.metric(free_channels=int((~ch).sum()))
        rec.metric(flux_uncorrected_jy_kms=flux, e_flux_formal_jy_kms=e_flux, area_beams=float(reg.sum() / c.pixels_per_beam))
        raw, formal = flux, e_flux
        if cfg["flux"]["injections"]:
            fixed = (v >= min(ln["velocity_range_kms"])) & (v <= max(ln["velocity_range_kms"])) if ln["velocity_range_kms"] else None
            try:
                miss = C.injection_test(c.replace(header=_with_rest(c.header, ln["rest_freq_hz"])), noise, m, ~ch, flux, flux_again(cfg, fixed, p["continuum_order"]), cfg["flux"]["injections"], cfg["seed"])
                if len(miss) < max(5, 0.8 * cfg["flux"]["injections"]):
                    raise InvalidDataError(f"Only {len(miss)} of {cfg['flux']['injections']} copies of the emission were found again.")
                # The larger error: the formula misses that the area was chosen from the same data, and the copies miss noise that the continuum fit has removed when few channels are free
                scatter = float(np.std(miss, ddof=1) * np.sqrt(1 + 1 / len(miss)))
                flux, e_flux = flux - float(miss.mean()), max(formal, scatter)
                rec.metric(flux_bias_jy_kms=float(miss.mean()), flux_scatter_jy_kms=scatter, injections=len(miss))
            except InvalidDataError as exc:
                rec.metric(injection_note=str(exc))
        else:
            rec.metric(injection_note="flux.injections is 0.")
        rec.metric(flux_jy_kms=flux, e_flux_jy_kms=e_flux)
        if (~ch).sum() >= 10:  # flux that the mean of the other channels would add if it went on under the line
            rec.metric(baseline_sigma=float(np.mean(s[~ch]) * np.sum(dv[ch]) / formal), baseline_chance=float(np.sqrt(ch.sum() / (~ch).sum())))
        out_px = _outside(c, reg)
        rec.metric(outside_beams=float(out_px.sum() / c.pixels_per_beam))
        if out_px.sum() >= 10 * c.pixels_per_beam:
            so, eo = C.spectrum(c, out_px, noise)
            rec.metric(flux_outside_jy_kms=float(np.sum((so * dv)[ch])), e_flux_outside_jy_kms=float(np.sqrt(nc * np.sum(((eo * dv)[ch]) ** 2))))
            if (~ch).sum() >= 10:
                level = np.array([robust_rms(np.asarray(c.data[k], float)[out_px] / (1 if noise.pattern is None else noise.pattern[out_px])) for k in range(len(v))])
                rec.metric(noise_line_over_free=float(np.nanmedian(level[ch]) / np.nanmedian(level[~ch])))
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
                k = physical.hi_mass(1.0, ln["distance_mpc"]) * np.sum((s * df)[ch]) / raw
                rec.metric(hi_mass_msun=float(k * flux), e_hi_mass_msun=float(abs(k) * e_flux))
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
        if cfg["flux"]["single_dish"]:
            total = c.replace(data=np.nansum(np.where(reg, np.asarray(c.data, float), 0.0)[ch] * dv[ch][:, None, None], 0), freq=c.freq[:1], unit="Jy/beam km/s")
            ratio, value, noise_sd = C.single_dish_ratio(total, read_image(cfg["flux"]["single_dish"]), ln["rest_freq_hz"], (float(v[ch].min()), float(v[ch].max())), cen)
            rec.metric(single_dish_ratio=ratio, single_dish_jy_beam_kms=value, e_single_dish_jy_beam_kms=noise_sd)
        plots.save(plots.spectrum(v, s, e, {f"{f['n']} Gaussian{'s' if f['n'] != 1 else ''}": linefit.gaussians(v, np.asarray(f["p"]))} if f["n"] else None, title=f"{ln['name']} profile", synthetic=syn), out.parent / "profile", ("png",))
        plots.save(plots.pv(sl, f"Position-velocity slice, position angle {pa:.0f}°"), out.parent / "pv", ("png",))


def report(cfg: dict[str, Any], work: str | Path) -> None:
    work, syn, ln = Path(work), cfg["mode"] == "synthetic", cfg["line"]
    c, mo, m = (read_json(work / p)["metrics"] for p in ("line/contsub.run.json", "moments/moments.run.json", "measure/measure.run.json"))
    r = Report(f"{ln['name']} cube analysis", syn)
    r.add("Channel noise", f"{c['median_channel_rms_jy'] * 1e3:.2f} mJy/beam in {c['channel_width_kms']:.2f} km/s" + (f"; {c['noise_edge_to_center']:.1f} times more in the noisiest part of the field than in the quietest" if c["noise_edge_to_center"] > 1.3 else ""))
    r.add("Line channels", f"{c['line_channels']} ({c['line_velocity_kms'][0]:.0f} to {c['line_velocity_kms'][1]:.0f} km/s)")
    how = f" (noise; corrected by {-m['flux_bias_jy_kms']:+.2g} after measuring {m['injections']} copies again)" if "flux_bias_jy_kms" in m else " (noise only, formal)"
    wrong = m.get("noise_line_over_free", 1) > 1.15 or not 0.85 <= m.get("single_dish_ratio", 1) <= 1.15
    warn = ". **Not reliable: the error is larger than the ±, see the failed checks.**" if wrong else ""
    r.add("Integrated flux", f"{m['flux_jy_kms']:.2f} ± {m['e_flux_jy_kms']:.2f} Jy km/s{how}{warn}", flux_jy_kms=m["flux_jy_kms"], e_flux_jy_kms=m["e_flux_jy_kms"])
    if "w50_kms" in m:
        r.add("Width at 50 % and 20 %", f"{m['w50_kms']:.0f} ± {m['e_w50_kms']:.0f} and {m['w20_kms']:.0f} ± {m['e_w20_kms']:.0f} km/s", w50_kms=m["w50_kms"], w20_kms=m["w20_kms"])
        r.add("Systemic velocity", f"{m['v_sys_kms']:.1f} ± {m['e_v_sys_kms']:.1f} km/s (radio convention, frame of the cube)", v_sys_kms=m["v_sys_kms"])
    if "hi_mass_msun" in m:
        r.add("HI mass", f"({m['hi_mass_msun'] / 1e9:.2f} ± {m['e_hi_mass_msun'] / 1e9:.2f}) × 10⁹ solar masses at {ln['distance_mpc']} Mpc{warn}", hi_mass_msun=m["hi_mass_msun"])
    if "molecular_mass_msun" in m:
        r.add("Molecular gas mass", f"{m['molecular_mass_msun']:.3g} solar masses with α_CO = {ln['alpha_co']}{warn}", molecular_mass_msun=m["molecular_mass_msun"])
    if "peak_column_density_cm2" in m:
        r.add("Peak column density", f"{m['peak_column_density_cm2']:.2e} cm⁻² (averaged over the beam)", peak_column_density_cm2=m["peak_column_density_cm2"])
    r.add("Kinematic position angle", f"{m['kinematic_pa_deg']:.0f}° (receding side)", kinematic_pa_deg=m["kinematic_pa_deg"])
    if syn:
        r.check("flux error (sigma)", abs(m["flux_jy_kms"] - TRUTH["flux_jy_kms"]) / m["e_flux_jy_kms"], 0, 3)
        r.check("HI mass against truth", m["hi_mass_msun"] / physical.hi_mass_velocity(TRUTH["flux_jy_kms"], ln["distance_mpc"]), 0.9, 1.1)
        r.check("systemic velocity error (sigma)", abs(m["v_sys_kms"] - TRUTH["v_sys"]) / m["e_v_sys_kms"], 0, 3)
        r.check("position angle error (degrees)", abs((m["kinematic_pa_deg"] - TRUTH["pa_deg"] + 180) % 360 - 180), 0, 5)
    few = "Fewer than 10 channels are free of emission. Look at the mask: noise may have been taken for emission."
    if "single_dish_ratio" in m:
        r.add("Flux in the beam of the single dish", f"{100 * m['single_dish_ratio']:.0f} % of the {m['single_dish_jy_beam_kms']:.0f} Jy km/s that the single dish measures", single_dish_ratio=m["single_dish_ratio"])
    name = "noise in the outer third of the field over the inner third, in units of the noise model"
    if "noise_outer_over_inner" in mo:
        r.check(name, mo["noise_outer_over_inner"], 0.87, 1.3, "From the negative values in line-free channels. In simulations, an error of the noise model within this range changes the flux by 1 % or less; at 2 and above, noise at the edge is taken for emission.")
    else:
        r.not_run(name, few)
    name = "noise in line channels over line-free channels, outside the emission"
    if "noise_line_over_free" in m:
        r.check(name, m["noise_line_over_free"], 0.9, 1.15, "A larger value means artefacts around the emission: sidelobes, or structure too large for the interferometer. The flux then has an error that is not in the ±.")
    else:
        r.not_run(name, few if m["outside_beams"] >= 10 else f"Only {m['outside_beams']:.0f} beams of the field have no emission; at least 10 are needed.")
    name = "flux that the baseline outside the line would add, over the flux error"
    if "baseline_sigma" in m:
        x = max(1.0, 3 * m["baseline_chance"])
        r.check(name, m["baseline_sigma"], -x, x, f"Within the flux error, or three times what chance gives ({m['baseline_chance']:.2f}). Outside this range, noise or continuum was taken for emission.")
    else:
        r.not_run(name, few)
    name = "sum of the line channels outside the emission, over the flux"
    if "flux_outside_jy_kms" in m:
        x = max(0.1, 3 * m["e_flux_outside_jy_kms"] / abs(m["flux_jy_kms"]))
        r.check(name, m["flux_outside_jy_kms"] / m["flux_jy_kms"], -x, x, "Within 10 %, about the accuracy of flux scales, or three times the noise. A negative value is a bowl: the interferometer misses smooth emission, and the flux is too low by an unknown amount.")
    else:
        r.not_run(name, f"Only {m['outside_beams']:.0f} beams of the field have no emission; at least 10 are needed.")
    name = "bias of the flux measurement, over the flux"
    if "flux_bias_jy_kms" in m:
        r.check(name, m["flux_bias_jy_kms"] / m["flux_jy_kms"], -0.1, 0.1, "From copies of the emission in the noise of this cube, measured in the same way. The flux is corrected for it.")
    else:
        r.not_run(name, m["injection_note"])
    if "single_dish_ratio" in m:
        r.check("flux over single-dish flux, in the single-dish beam", m["single_dish_ratio"], 0.85, 1.15, "Two flux scales that are each right to 5-10 %. A lower value means that the interferometer misses smooth emission.")
    if "width_note" in m:
        r.not_run("line width and systemic velocity", m["width_note"])
    r.figures += [("moments/moment0.png", "Integrated intensity"), ("moments/moment1.png", "Intensity-weighted velocity"), ("measure/profile.png", "Global profile with its 1σ band"), ("measure/pv.png", "Slice along the kinematic major axis")]
    r.limits += ["Flux errors contain noise only. Add the flux-scale error, usually 5 to 10 %.", "The cube must be corrected for the primary beam before fluxes and masses are used.",
                 "Emission below the mask's sensitivity is missing from the flux." + ("" if "single_dish_ratio" in m else " So is structure larger than the shortest baselines can see. The checks find only strong cases of that; a single-dish cube in flux.single_dish measures it."), "HI masses assume optically thin gas.",
                 "The kinematic position angle has no error estimate. Beam smearing and motion along a bar can turn it by about ten degrees."]
    r.write(work)
