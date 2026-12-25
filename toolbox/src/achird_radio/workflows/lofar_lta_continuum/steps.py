"""Steps of the LOFAR continuum workflow.

Order: acquire, preprocess (flag, average), calibrate (bandpass from the calibrator, then phases against a sky model), image (with self-calibration), find sources, validate, report.

This is direction-independent calibration. It gives good images within the central part of the field. Images at LoTSS depth and 6″ need direction-dependent calibration with ddf-pipeline, LINC and Rapthor or facetselfcal.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np
from astropy import units as u
from astropy.table import Table

from achird_radio.calibration import averaging, dp3, flagging, flux_scale
from achird_radio.calibration.h5parm import write_h5parm
from achird_radio.calibration.skymodel import Component, SkyModel
from achird_radio.calibration.solve import SolveConfig, apply_solutions, calibrate_ms
from achird_radio.core import ms as msio
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.external import ToolRunner
from achird_radio.core.image import read_image
from achird_radio.core.provenance import RunRecord
from achird_radio.imaging import quicklook, selfcal, wsclean
from achird_radio.source_finding import catalog as cats
from achird_radio.source_finding import completeness, gaussfit, pybdsf
from achird_radio.visualisation import plots
from achird_radio.workflows.common import Report, read_json, write_json

logger = logging.getLogger(__name__)
SYNTH_FIELD = (180.0, 52.0)


def _synthetic(cfg) -> bool:
    return cfg["mode"] == "synthetic"


# ---------------------------------------------------------------- acquire

def acquire(cfg: dict[str, Any], out: str | Path) -> None:
    """Simulate, or stage and download. Writes ``inputs.json`` with the paths of the Measurement Sets."""
    out = Path(out)
    with RunRecord("acquire", out.parent, cfg["data"] | {"mode": cfg["mode"], "seed": cfg["seed"]}, _synthetic(cfg)) as rec:
        paths = simulate(out.parent.resolve(), cfg["seed"]) if _synthetic(cfg) else _from_archive(cfg, out.parent, rec)
        write_json(out.parent / "inputs.json", paths)
        for p in [*paths["target"], *([paths["calibrator"]] if paths["calibrator"] else [])]:
            rec.add_input(p)
            rec.metric(**{Path(p).name: msio.info(p).summary()})


def _from_archive(cfg, dest: Path, rec: RunRecord) -> dict[str, Any]:
    d = cfg["data"]
    if d["target_ms"]:
        return {"target": [str(Path(p).resolve()) for p in d["target_ms"]], "calibrator": str(Path(d["calibrator_ms"]).resolve()) if d["calibrator_ms"] else None, "truth": None}
    from achird_radio.data_access import lta, retrieve

    if not d["target_surls"]:
        raise InvalidDataError("Set data.target_ms, or data.target_surls with a list of LTA files.")
    surls = {"target": lta.read_surls(d["target_surls"]), "calibrator": lta.read_surls(d["calibrator_surls"]) if d["calibrator_surls"] else []}
    state = dest / "stage_request.json"  # kept outside the rule output, so a restart continues the same request
    service = lta.StageIT()
    if state.exists():
        request = read_json(state)["request_id"]
    else:
        request = service.stage([s for v in surls.values() for s in v])
        write_json(state, {"request_id": request, "files": [s.url for v in surls.values() for s in v]})
    status = service.wait(request, on_update=lambda s: logger.info("staging request %s: %s", request, s))
    rec.metric(stage_request=request, stage_state=status["state"])
    if not (d["webdav_list"] and d["macaroon_file"]):
        raise InvalidDataError(f"Staging request {request} is complete ({status['state']}). Save the download list and the macaroon from the LTA message, set data.webdav_list and data.macaroon_file, and run again.")
    got = lta.download_staged(d["webdav_list"], d["macaroon_file"], dest / "archive")
    got.raise_on_failure()
    found: dict[str, list[str]] = {"target": [], "calibrator": []}
    for r in got.done:
        name = Path(r.path).name
        kind = "calibrator" if any(name in s.url for s in surls["calibrator"]) else "target"
        files = retrieve.extract_tar(r.path, dest / "ms" / kind) if ".tar" in name else [Path(r.path)]
        found[kind] += [str(p.parent) for p in files if p.name == "table.dat" and p.parent.name.upper().endswith(".MS")]
    if not found["target"]:
        raise InvalidDataError("The downloaded files hold no Measurement Set for the target.")
    if len(found["calibrator"]) > 1:
        raise InvalidDataError("Give one Measurement Set for the calibrator; combine its subbands with DP3 (msin=[...]) first.")
    return {"target": sorted(found["target"]), "calibrator": found["calibrator"][0] if found["calibrator"] else None, "truth": None}


def simulate(dest: Path, seed: int = 1) -> dict[str, Any]:
    """Two bands of a 24-antenna array at 144 MHz: 30 point sources, a bandpass per antenna, a drifting ionosphere, interference and noise. Also a calibrator (3C196)."""
    r = np.random.default_rng(seed)
    n_ant, n_time, n_chan = 24, 120, 16
    ra0, dec0 = SYNTH_FIELD
    comps = []
    flux = 0.08 * (1 - r.random(30)) ** (-1 / 1.0)
    flux = np.sort(np.clip(flux, None, 4.0))[::-1]
    pos: list[tuple[float, float]] = []
    while len(pos) < len(flux):  # keep the sources three beams apart, so that the comparison with the truth is unambiguous
        x, y = r.uniform(-1.2, 1.2, 2)
        if all(np.hypot(x - a, y - b) > 0.08 for a, b in pos):
            pos.append((x, y))
    for k, (f, (x, y)) in enumerate(zip(flux, pos)):
        comps.append(Component(ra0 + x / np.cos(np.radians(dec0)), dec0 + y, float(f), 144e6, (float(r.normal(-0.75, 0.15)),), name=f"T{k:03d}"))
    sky = SkyModel(comps)
    out: dict[str, Any] = {"target": [], "calibrator": None, "truth": str(dest / "truth.ecsv"), "initial_model": str(dest / "initial.skymodel")}
    tec = 0.004 * np.cumsum(r.normal(size=(n_time, n_ant)), 0) + 0.05 * r.normal(size=n_ant)
    tec -= tec[:, :1]
    clock = 4e-9 * r.normal(size=n_ant)
    amp, slope = 1 + 0.08 * r.normal(size=(n_ant, 2)), 0.1 * r.normal(size=(n_ant, 2))
    from achird_radio.calibration.ionosphere import clock_phase, tec_phase

    freqs = [139e6 + 195312.5 * np.arange(n_chan), 139e6 + 195312.5 * np.arange(36, 36 + n_chan)]

    def bandpass(f):
        a = amp[:, None] * (1 + slope[:, None] * ((f - 144e6) / 5e6)[None, :, None])
        return a * np.exp(1j * clock_phase(clock[:, None], f))[..., None]  # (ant, chan, pol)

    for b, f in enumerate(freqs):
        c = msio.SimConfig(ra0, dec0, n_ant, 4000.0, tuple(f), n_time, 60.0, seed=seed, sefd_noise_jy=0.8)
        *_, uvw = msio.simulated_layout(c)
        g = bandpass(f)[None] * np.exp(1j * tec_phase(tec[:, :, None], f))[..., None]
        p = dest / f"target_band{b}.ms"
        _remove(p, only_synthetic=True)
        msio.simulate_ms(p, c, sky.predict(uvw, f, ra0, dec0), g)
        _interference(p, r)
        out["target"].append(str(p))
    f = np.concatenate(freqs)
    cra, cdec = 123.400, 48.217
    c = msio.SimConfig(cra, cdec, n_ant, 4000.0, tuple(f), 10, 60.0, 60000.25, seed, 0.8)
    model = np.broadcast_to(flux_scale.calibrator_flux("3C196", f, "SH12"), (len(msio.simulated_layout(c)[-1]), len(f)))
    _remove(dest / "calibrator.ms", only_synthetic=True)
    msio.simulate_ms(dest / "calibrator.ms", c, model, np.broadcast_to(bandpass(f)[None], (10, n_ant, len(f), 2)))
    out["calibrator"] = str(dest / "calibrator.ms")

    n = len(comps)
    t = Table({"source_id": [x.name for x in comps], "ra": [x.ra for x in comps] * u.deg, "dec": [x.dec for x in comps] * u.deg, "total_flux": [x.flux for x in comps] * u.Jy, "freq": np.full(n, 144.0) * u.MHz,
               "alpha": [x.spectrum[0] for x in comps]})
    t.meta["data_kind"] = "SYNTHETIC"
    t.write(dest / "truth.ecsv", overwrite=True)
    # The model that calibration starts from is incomplete and has 10 % flux errors, like a real one
    SkyModel([Component(x.ra, x.dec, x.flux * float(1 + 0.1 * r.normal()), 144e6, (-0.7,), name=x.name) for x in comps if x.flux > 0.3]).write(dest / "initial.skymodel")
    return out


def _interference(path: Path, r: np.random.Generator) -> None:
    """Two broadband bursts and one persistent narrow signal."""
    for b in msio.iter_blocks(path):
        v = b.vis.copy()
        ts = np.unique(b.time)
        for t in r.choice(ts, min(2, len(ts)), replace=False):
            k = b.time == t
            v[k] += 60 * np.exp(2j * np.pi * r.random((k.sum(), 1, 1)))
        v[:, 11] += 40 * np.exp(2j * np.pi * r.random((len(v), 1)))
        msio.write_column(path, "DATA", iter([(b.rows, v.astype(np.complex64))]))


# ---------------------------------------------------------------- preprocess

def preprocess(cfg: dict[str, Any], acquired: str | Path, out: str | Path) -> None:
    """Flag interference at full resolution, then average. The input sets are not changed, apart from their FLAG column with the built-in engine and AOFlagger."""
    out, c = Path(out), cfg["preprocess"]
    src = read_json(Path(acquired).parent / "inputs.json")
    with RunRecord("preprocess", out.parent, c, _synthetic(cfg)) as rec:
        res: dict[str, Any] = {**src, "target": []}
        jobs = [(p, "target") for p in src["target"]] + ([(src["calibrator"], "calibrator")] if src["calibrator"] else [])
        for path, kind in jobs:
            dst = out.parent / f"{Path(path).stem}.ms"
            _remove(dst)
            tf = c["time_average"] if kind == "target" else 1
            if c["engine"] == "dp3":
                rec.add_tool(dp3.run_dp3(dp3.lofar_hba_preprocess(str(Path(path).resolve()), str(dst.resolve()), tf, c["chan_average"]), out.parent / f"{dst.stem}.parset", mounts=[path, out.parent]))
            elif c["engine"] in ("builtin", "aoflagger"):
                if c["engine"] == "aoflagger":
                    rec.add_tool(flagging.run_aoflagger(path, log=out.parent / f"{dst.stem}-aoflagger.log"))
                rep = flagging.flag_ms(path, flagging.FlagConfig(threshold=c["flag_threshold"]), edge_channels=c["edge_channels"], dry_run=False) if c["engine"] == "builtin" else {}
                if rep and (bad := flagging.bad_antennas(rep)):
                    logger.warning("%s: antennas %s are almost completely flagged", dst.stem, bad)
                rec.metric(**{f"{dst.stem}_flagged": rep.get("flagged_after")})
                averaging.average_ms(path, dst, tf, c["chan_average"])
            else:
                raise InvalidDataError("preprocess.engine must be builtin, aoflagger or dp3.")
            rec.add_output(dst)
            if kind == "target":
                res["target"].append(str(dst.resolve()))
            else:
                res["calibrator"] = str(dst.resolve())
        write_json(out.parent / "inputs.json", res)


def _remove(p: Path, only_synthetic: bool = False) -> None:
    """Remove a Measurement Set that an earlier run of this step left behind."""
    import shutil

    if (p / "table.dat").exists():
        if only_synthetic and not msio.info(p).synthetic:
            raise InvalidDataError(f"{p} holds real data and will not be replaced by a simulation. Use another work folder.")
        shutil.rmtree(p)


# ---------------------------------------------------------------- calibrate

def _sky(cfg, src: dict[str, Any], out: Path) -> SkyModel:
    c = cfg["skymodel"]
    if c["file"]:
        return SkyModel.read(c["file"])
    if src.get("initial_model"):
        return SkyModel.read(src["initial_model"])
    from achird_radio.data_access import astron_vo

    ra, dec = msio.info(src["target"][0]).phase_center[0]
    t = astron_vo.catalog(c["collection"], (ra, dec), c["radius_deg"])
    sky = SkyModel.from_catalog(t, c["alpha"], c["min_flux_jy"])
    if not sky.components:
        raise InvalidDataError(f"{c['collection']} has no source above {c['min_flux_jy']} Jy within {c['radius_deg']}° of the field.")
    sky.write(out / "initial.skymodel")
    return sky


def calibrate(cfg: dict[str, Any], prepared: str | Path, out: str | Path) -> None:
    """Bandpass and flux scale from the calibrator, then phases of the target against a sky model.

    The model has no station beam. With LOFAR data that is good enough to start self-calibration when the brightest sources are well inside the station beam; otherwise use ``preprocess.engine: dp3`` and DP3's beam-aware ``gaincal``.
    """
    out, c = Path(out), cfg["calibration"]
    src = read_json(Path(prepared).parent / "inputs.json")
    base = SolveConfig(min_uv_lambda=c["min_uv_lambda"])
    with RunRecord("calibrate", out.parent, {**c, "skymodel": cfg["skymodel"]}, _synthetic(cfg)) as rec:
        bp = None
        if src["calibrator"]:
            meta = msio.info(src["calibrator"])
            ra, dec = meta.phase_center[0]
            name = cfg["data"]["calibrator"] or flux_scale.nearest_calibrator(ra, dec)
            if name is None:
                raise InvalidDataError(f"No flux calibrator is known at {ra:.3f} {dec:+.3f}. Set data.calibrator.")
            f0 = float(np.mean(meta.freq[0]))
            fl = lambda f: flux_scale.calibrator_flux(name, f, c["flux_scale"])  # noqa: E731
            bp = calibrate_ms(src["calibrator"], lambda b: np.broadcast_to(fl(b.freq), (1, len(b.time), len(b.freq))).astype(complex), solint_time=10**9, solint_chan=1, cfg=base)
            rec.metric(calibrator=name, calibrator_flux_jy=float(fl(f0)), calibrator_freq_hz=f0, bandpass_converged=bp.converged_fraction, bandpass_reduced_chi2=float(np.nanmedian(bp.chi2_red)))
            write_h5parm(out.parent / "bandpass.h5", bp, meta.positions, overwrite=True)
            rec.add_output(out.parent / "bandpass.h5")
        sky = _sky(cfg, src, out.parent)
        rec.metric(model_components=len(sky.components), model_flux_jy=float(sum(x.flux for x in sky.components)))
        for p in src["target"]:
            col = "DATA"
            if bp is not None:
                apply_solutions(p, bp, "DATA", "BANDPASS_DATA")
                col = "BANDPASS_DATA"
            sol = calibrate_ms(p, sky, column=col, solint_time=c["target_solint"], solint_chan=c["target_solchan"], cfg=SolveConfig("phase", min_uv_lambda=c["min_uv_lambda"])).referenced(0)
            lost = apply_solutions(p, sol, col, "PHASED_DATA")
            stem = Path(p).stem
            write_h5parm(out.parent / f"phase_{stem}.h5", sol, msio.info(p).positions, overwrite=True)
            rec.add_output(out.parent / f"phase_{stem}.h5")
            rec.metric(**{f"{stem}_phase_converged": sol.converged_fraction, f"{stem}_without_solution": lost["without_solution"]})
        write_json(out.parent / "inputs.json", src)


# ---------------------------------------------------------------- image

def image(cfg: dict[str, Any], calibrated: str | Path, out: str | Path) -> None:
    out, c, sc = Path(out), cfg["imaging"], cfg["selfcal"]
    src = read_json(Path(calibrated).parent / "inputs.json")
    with RunRecord("image", out.parent, {"imaging": c, "selfcal": sc}, _synthetic(cfg)) as rec:
        if c["engine"] == "builtin":
            q = quicklook.image_ms(src["target"], c["size"], c["scale_arcsec"], "PHASED_DATA", robust=float(c["weight"].split()[-1]), niter=c["niter"], threads=c["threads"])
            q.restored.write(out.parent / "target.fits", "built-in imager, no self-calibration")
            rec.metric(history=[], best_cycle=0)
        elif c["engine"] == "wsclean":
            ic = wsclean.WSCleanConfig(c["size"], c["scale_arcsec"], c["weight"], niter=c["niter"], multiscale=c["multiscale"], channels_out=c["channels_out"], join_channels=c["channels_out"] > 1,
                                       fit_spectral_pol=min(3, c["channels_out"]) if c["channels_out"] > 1 else None, taper_arcsec=c["taper_arcsec"], threads=c["threads"], auto_mask=4.0, auto_threshold=1.0)
            runner, col = ToolRunner.from_environment(), "PHASED_DATA"
            if sc["enabled"]:
                cycles = [selfcal.Cycle("phase", s, 0, 7.0) for s in sc["phase_solint"]] + [selfcal.Cycle("complex", s, 0, 5.0) for s in sc["complex_solint"]]
                res = selfcal.selfcal(src["target"], out.parent / "selfcal", ic, cycles, column=col, runner=runner)
                rec.metric(history=res.history, best_cycle=res.best_cycle)
                col = "CORRECTED_DATA"
            from dataclasses import replace

            r = wsclean.image(src["target"], out.parent / "final", replace(ic, column=col, primary_beam=c["primary_beam"], update_model=False), runner)
            rec.add_tool(r.tool, runner.version("wsclean"))
            im = read_image(r.image)
            im.write(out.parent / "target.fits", "achird-radio lofar_lta_continuum final image")
            if c["primary_beam"]:
                read_image(r.products["image"]).write(out.parent / "target_flat_noise.fits")
        else:
            raise InvalidDataError("imaging.engine must be wsclean or builtin.")
        im = read_image(out.parent / "target.fits")
        from achird_radio.imaging.mosaic import robust_rms

        meta = msio.info(src["target"][0])
        f, edge = float(meta.freq[0].mean()), 0.35 * c["size"] * c["scale_arcsec"] / 3600  # 70 % of the way from the centre to the edge
        width = float(np.abs(np.diff(meta.freq[0])).min()) if len(meta.freq[0]) > 1 else 0.0
        loss = 1 - float(averaging.time_smearing(edge, im.beam.min, meta.interval) * averaging.bandwidth_smearing(edge, im.beam.min, max(width, 1.0), f))
        if loss > 0.1:
            logger.warning("Averaging lowers peaks by up to %.0f %% at %.2f degrees from the centre. Average less in time or frequency.", 100 * loss, edge)
        rec.metric(rms_jy=robust_rms(im.data), peak_jy=float(np.nanmax(im.data)), beam=[im.beam.maj, im.beam.min, im.beam.pa], smearing_loss=loss, smearing_radius_deg=edge)
        rec.add_output(out.parent / "target.fits")


# ---------------------------------------------------------------- find and validate

def _finder(cfg):
    c = cfg["finding"]
    return lambda im: gaussfit.find_sources(im, gaussfit.FinderConfig(c["peak_sigma"], c["island_sigma"]))


def find(cfg: dict[str, Any], img: str | Path, out: str | Path) -> None:
    out, c = Path(out), cfg["finding"]
    with RunRecord("find", out.parent, c, _synthetic(cfg)) as rec:
        rec.add_input(img)
        if c["engine"] == "pybdsf":
            flat = Path(img).with_name("target_flat_noise.fits")
            t = pybdsf.run(img, out.parent / "pybdsf", pybdsf.PyBDSFConfig(c["peak_sigma"], c["island_sigma"], atrous=c["atrous"]), flat if flat.exists() else None).sources
        elif c["engine"] == "builtin":
            t = _finder(cfg)(read_image(img))
        else:
            raise InvalidDataError("finding.engine must be pybdsf or builtin.")
        if len(t):
            t = cats.flag_near_bright(t, 5 * read_image(img).beam.maj)
        t.meta["data_kind"] = "SYNTHETIC" if _synthetic(cfg) else "OBSERVATION"
        cats.write_catalog(t, out.parent / "sources.ecsv")
        cats.write_regions(t, out.parent / "sources.reg")
        rec.metric(n_sources=len(t))
        rec.add_output(out.parent / "sources.ecsv")


def validate(cfg: dict[str, Any], img: str | Path, cat: str | Path, acquired: str | Path, out: str | Path) -> None:
    """Compare fluxes and positions with the truth or with a published catalogue, and measure completeness by injecting sources."""
    out, c = Path(out), cfg["validation"]
    with RunRecord("validate", out.parent, c, _synthetic(cfg)) as rec:
        im, t = read_image(img), cats.read_catalog(cat)
        f0 = float(np.mean(im.require_freq()))
        truth = read_json(Path(acquired).parent / "inputs.json").get("truth")
        if truth:
            ref = Table.read(truth)
            ref["total_flux"] = np.asarray(ref["total_flux"]) * (f0 / 144e6) ** np.asarray(ref["alpha"])
            scale, name = 0.0, "truth"
        else:
            from achird_radio.data_access import astron_vo

            half = 0.5 * im.data.shape[0] * im.pixel_scale[0] / 3600
            ref = astron_vo.catalog(c["collection"], tuple(im.wcs.pixel_to_world_values(im.data.shape[1] / 2, im.data.shape[0] / 2)), half)
            ref["total_flux"] = np.asarray(ref["total_flux"]) * (f0 / 1e6 / np.asarray(ref["freq"])) ** -0.7
            scale, name = 0.1, c["collection"]
        m = cats.match(t, ref, c["match_arcsec"], max(120.0, 3 * c["match_arcsec"]))
        if len(m) < 3:
            raise InvalidDataError(f"Only {len(m)} sources match {name}; the image or its position is wrong, or match_arcsec is too small.")
        a, b = t[np.asarray(m["index_a"])], ref[np.asarray(m["index_b"])]
        s, e, r = np.asarray(a["total_flux"]), np.hypot(np.asarray(a["e_total_flux"]), scale * np.asarray(a["total_flux"])), np.asarray(b["total_flux"])
        bright = s > 10 * e if (s > 10 * e).sum() >= 3 else np.ones(len(s), bool)
        dra = (np.asarray(a["ra"]) - np.asarray(b["ra"])) * np.cos(np.radians(np.asarray(b["dec"]))) * 3600
        ddec = (np.asarray(a["dec"]) - np.asarray(b["dec"])) * 3600
        rec.metric(reference=name, matched=len(m), expected_false_matches=m.meta["expected_false"], flux_ratio=float(np.median((s / r)[bright])), flux_ratio_scatter=float(1.4826 * np.median(np.abs((s / r)[bright] - np.median((s / r)[bright])))),
                   offset_ra_arcsec=float(np.median(dra[bright])), offset_dec_arcsec=float(np.median(ddec[bright])), position_scatter_arcsec=float(np.hypot(dra[bright], ddec[bright]).mean() / np.sqrt(np.pi / 2)))
        plots.save(plots.comparison(r, s, None, e, f"Flux density, {name} (Jy)", "Flux density, this image (Jy)", "Flux scale", synthetic=_synthetic(cfg)), out.parent / "flux", ("png",))
        plots.save(plots.image(im, title="Continuum image", markers=t, scale_bar_arcsec=1800), out.parent / "image", ("png",))
        false = completeness.false_detections(im, _finder(cfg))
        rec.metric(false_detections=false)
        if c["completeness"]:
            rms = float(np.nanmedian(np.asarray(t["rms"])))
            comp = completeness.measure(im, (3 * rms, 40 * rms), 8, c["n_per_bin"], sources=t, finder=_finder(cfg), seed=cfg["seed"])
            comp.bins.write(out.parent / "completeness.ecsv", overwrite=True)
            rec.metric(completeness_95_jy=comp.level(0.95))
            plots.save(plots.completeness(comp.bins, "Completeness (built-in finder)", _synthetic(cfg)), out.parent / "completeness", ("png",))


def report(cfg: dict[str, Any], work: str | Path) -> None:
    work, syn = Path(work), _synthetic(cfg)
    im, fd, va, ca = (read_json(work / p)["metrics"] for p in ("image/image.run.json", "catalogue/find.run.json", "validate/validate.run.json", "calibrate/calibrate.run.json"))
    r = Report("LOFAR continuum image and catalogue", syn)
    r.add("Image noise", f"{im['rms_jy'] * 1e3:.2f} mJy/beam", rms_jy=im["rms_jy"])
    r.add("Beam", f"{im['beam'][0]:.1f}″ × {im['beam'][1]:.1f}″, position angle {im['beam'][2]:.0f}°", beam=im["beam"])
    if im["history"]:
        h = im["history"]
        r.add("Self-calibration", " → ".join(f"{x['dynamic_range']:.0f}" for x in h) + f" (dynamic range; cycle {im['best_cycle']} was used)", selfcal=h)
    r.add("Peak loss from averaging", f"at most {100 * im['smearing_loss']:.1f} % at {im['smearing_radius_deg']:.2f}° from the centre", smearing_loss=im["smearing_loss"])
    r.add("Sources", str(fd["n_sources"]), n_sources=fd["n_sources"])
    r.add(f"Flux ratio to {va['reference']}", f"{va['flux_ratio']:.3f} (scatter {va['flux_ratio_scatter']:.3f}, {va['matched']} matches)", flux_ratio=va["flux_ratio"])
    r.add("Position offset", f"{va['offset_ra_arcsec']:+.2f}″ in RA, {va['offset_dec_arcsec']:+.2f}″ in Dec", offset_ra_arcsec=va["offset_ra_arcsec"], offset_dec_arcsec=va["offset_dec_arcsec"])
    if va.get("completeness_95_jy") is not None:
        r.add("95 % complete at", f"{va['completeness_95_jy'] * 1e3:.1f} mJy", completeness_95_jy=va["completeness_95_jy"])
    beam = im["beam"][0]
    if syn:
        r.check("flux ratio", va["flux_ratio"], 0.95, 1.05, "Calibration against 3C196 must recover the true flux scale.")
        r.check("position offset (arcsec)", float(np.hypot(va["offset_ra_arcsec"], va["offset_dec_arcsec"])), 0, beam / 20, "One twentieth of the beam.")
        r.check("matched true sources", va["matched"], 18, 30, "Out of 30 simulated sources.")
        if im["history"]:
            r.check("self-calibration gain", max(x["dynamic_range"] for x in im["history"]) / im["history"][0]["dynamic_range"], 1.0, 1e3)
    else:
        r.check("flux ratio", va["flux_ratio"], 0.8, 1.25, "Differences above 20-25 % point to a flux-scale or beam problem.")
        r.check("position offset (arcsec)", float(np.hypot(va["offset_ra_arcsec"], va["offset_dec_arcsec"])), 0, beam / 3)
    r.check("peak loss from averaging", im["smearing_loss"], 0, 0.1, "Lower preprocess.time_average or chan_average when this fails.")
    if "bandpass_converged" in ca:
        r.check("bandpass solutions converged", ca["bandpass_converged"], 0.95, 1.0)
    else:
        r.not_run("bandpass solutions converged", "There is no calibrator observation, so the flux scale rests on the sky model alone.")
    r.figures += [("validate/image.png", "The image with the catalogued sources"), ("validate/flux.png", "Integrated flux densities against the reference")]
    if (work / "validate/completeness.png").exists():
        r.figures.append(("validate/completeness.png", "Fraction of injected sources that is found, with 95 % intervals"))
    r.limits += ["Calibration is direction-independent. Sources far from the centre keep ionospheric errors.", "Flux errors in the catalogue are fit errors. Add the flux-scale error with with_systematics().",
                 "Completeness and false detections are measured with the built-in finder, also when PyBDSF made the catalogue."]
    if not syn and not cfg["imaging"]["primary_beam"]:
        r.limits.append("The image is not corrected for the primary beam, so fluxes are too low away from the centre.")
    r.write(work)


