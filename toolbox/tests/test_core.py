"""Core: contracts, units, images, caching, chunking and external tools."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest
from astropy import units as u
from astropy.io import fits
from astropy.table import Table

from achird_radio.core import ms
from achird_radio.core import units as U
from achird_radio.core.cache import TableCache, key_for
from achird_radio.core.contracts import Column, Schema
from achird_radio.core.errors import ExternalToolError, InvalidDataError
from achird_radio.core.external import ToolRunner
from achird_radio.core.image import (
    Beam,
    RadioImage,
    common_beam,
    convolve_to_beam,
    gaussian_kernel,
    make_wcs,
    read_image,
)
from achird_radio.core.parallel import iter_image_tiles, plan_chunks, pmap
from achird_radio.core.provenance import RunRecord


def test_schema_converts_units_and_refuses_to_guess():
    s = Schema("t", (Column("flux", "Jy"), Column("note", None, False)))
    t = Table({"flux": [1000.0, 2000.0]})
    with pytest.raises(InvalidDataError, match="no unit"):
        s.validate(t)
    t["flux"].unit = "mJy"
    assert np.allclose(s.validate(t)["flux"], [1, 2])
    assert np.allclose(t["flux"], [1000, 2000]), "the input table must not change"
    t["flux"].unit = "m"
    with pytest.raises(InvalidDataError, match="expected Jy"):
        s.validate(t)
    with pytest.raises(InvalidDataError, match="missing"):
        s.validate(Table({"x": [1]}))


def test_brightness_temperature_matches_astropy():
    omega = U.beam_solid_angle(6.0, 5.0) * u.sr
    want = (1 * u.Jy / omega).to(u.K, u.brightness_temperature(144 * u.MHz)).value
    assert U.jybeam_to_kelvin(1.0, 144e6, 6.0, 5.0) == pytest.approx(want, rel=1e-6)
    assert U.kelvin_to_jybeam(want, 144e6, 6.0, 5.0) == pytest.approx(1.0, rel=1e-6)


@pytest.mark.parametrize("convention", ["radio", "optical", "relativistic"])
def test_velocity_matches_astropy(convention):
    eq = getattr(u, f"doppler_{convention}")(U.HI_REST_HZ * u.Hz)
    want = (1.40e9 * u.Hz).to(u.m / u.s, eq).value
    assert U.freq_to_velocity(1.40e9, U.HI_REST_HZ, convention) == pytest.approx(want, rel=1e-9)


def test_beam_covariance_round_trip_and_deconvolution():
    for pa in (0, 30, 90, 150):
        b = Beam.from_covariance(Beam(12, 7, pa).covariance())
        assert (b.maj, b.min) == pytest.approx((12, 7))
        assert b.pa % 180 == pytest.approx(pa % 180, abs=1e-6)
    src, psf = Beam(9, 4, 40), Beam(6, 5, 100)
    got = Beam.from_covariance(src.covariance() + psf.covariance()).deconvolve(psf)
    assert (got.maj, got.min, got.pa) == pytest.approx((9, 4, 40))
    assert psf.deconvolve(psf) is None


def test_position_angle_runs_from_north_to_east():
    """A beam at PA 90 is extended along right ascension, which is the x axis of a north-up image."""
    k = gaussian_kernel(Beam(20, 5, 90).covariance(), make_wcs(10, 20, 64, 1.0))
    h = k.shape[0] // 2
    assert k[h, h + 8] > 0.5 > k[h + 8, h]


def test_convolution_conserves_flux_and_common_beam_contains_inputs():
    w = make_wcs(150, 40, 128, 1.0)
    b = Beam(6, 5, 20)
    img = np.zeros((128, 128))
    k = gaussian_kernel(b.covariance(), w)
    h = k.shape[0] // 2
    img[64 - h:64 + h + 1, 64 - h:64 + h + 1] = k  # 1 Jy point source
    im = RadioImage(img, w, fits.Header(), b, np.array([144e6]))
    out = convolve_to_beam(im, Beam(10, 9, 70))
    assert out.data.sum() / out.pixels_per_beam == pytest.approx(img.sum() / im.pixels_per_beam, rel=1e-3)
    assert out.data.max() == pytest.approx(1.0, rel=5e-3), "a point source keeps its peak in Jy/beam"
    bs = [Beam(6, 5, 0), Beam(6, 5, 90), Beam(7, 4, 30)]
    c = common_beam(bs)
    assert all(c.deconvolve(x) is not None for x in bs)
    with pytest.raises(InvalidDataError, match="does not contain"):
        convolve_to_beam(out, b)


def test_image_round_trip_keeps_beam_frequency_and_degenerate_axes(tmp_path):
    w = make_wcs(150, 40, (40, 30), 1.5)
    f = 1.4e9 + 1e6 * np.arange(5)
    cube = RadioImage(np.random.default_rng(0).normal(size=(5, 30, 40)).astype("f4"), w, fits.Header(), Beam(6, 5, 20), f)
    r = read_image(cube.write(tmp_path / "c.fits"))
    assert r.is_cube and np.array_equal(r.data, cube.data)
    assert np.allclose(r.freq, f, rtol=1e-12)
    assert (r.beam.maj, r.beam.min, r.beam.pa) == pytest.approx((6, 5, 20))
    h = w.to_header()
    h.update({"CTYPE3": "STOKES", "CRVAL3": 1.0, "CRPIX3": 1.0, "CDELT3": 1.0, "CTYPE4": "FREQ", "CRVAL4": 150e6, "CRPIX4": 1.0, "CDELT4": 1e6})
    d = np.stack([np.full((30, 40), v, "f4") for v in (1, 2)])[None]
    fits.writeto(tmp_path / "s.fits", d, h)
    assert read_image(tmp_path / "s.fits", stokes="Q").data[0, 0] == 2
    assert read_image(tmp_path / "s.fits").freq == pytest.approx([150e6])
    with pytest.raises(InvalidDataError, match="not V"):
        read_image(tmp_path / "s.fits", stokes="V")
    with pytest.raises(InvalidDataError, match="no restoring beam"):
        read_image(tmp_path / "s.fits").require_beam()


def test_chunks_cover_everything_once():
    c = plan_chunks(1003, 10, max_bytes=640, multiple_of=8)
    assert [i for s in c for i in range(s.start, s.stop)] == list(range(1003))
    assert all((s.stop - s.start) % 8 == 0 for s in c[:-1]) and c[0].stop == 64
    hit = np.zeros((50, 70), int)
    for _, core in iter_image_tiles((50, 70), 16, 4):
        hit[core] += 1
    assert (hit == 1).all()


@pytest.mark.parametrize("backend", ["serial", "threads", "processes"])
def test_pmap_keeps_order(backend):
    assert pmap(abs, [-3, -1, -2], backend, 2) == [3, 1, 2]


def test_cache_keeps_units_and_reports_hits(tmp_path):
    c = TableCache("t", root=tmp_path)
    t = Table({"ra": [1.5] * u.deg})
    k = key_for(q="x")
    calls = []
    for _ in range(2):
        out = c.fetch(k, lambda: calls.append(1) or t, query="x")
    assert len(calls) == 1 and out["ra"].unit == u.deg and out.meta["cache"]["from_cache"]


def test_runner_reports_failures_with_output(tmp_path):
    r = ToolRunner()
    ok = r.run([sys.executable, "-c", "print('hello')"], log=tmp_path / "l.txt")
    assert ok.tail == "hello" and "hello" in (tmp_path / "l.txt").read_text(encoding="utf-8")
    with pytest.raises(ExternalToolError, match="boom"):
        r.run([sys.executable, "-c", "raise SystemExit('boom')"])
    with pytest.raises(ExternalToolError, match="not found"):
        r.run(["no-such-program-achird-radio"])


def test_container_commands_mount_only_what_is_needed(tmp_path):
    (tmp_path / "sub").mkdir()
    cmd = ToolRunner("docker", "img").wrap(["wsclean", "a; rm -rf /"], tmp_path, [tmp_path / "sub"])
    assert cmd.count("--volume") == 1 and cmd[-1] == "a; rm -rf /" and cmd[cmd.index("--network") + 1] == "none"
    with pytest.raises(ExternalToolError):
        import os

        os.environ["ACHIRD_RADIO_CONTAINER"] = "podman:x"
        try:
            ToolRunner.from_environment()
        finally:
            del os.environ["ACHIRD_RADIO_CONTAINER"]


def test_run_record_is_written_on_failure(tmp_path):
    (tmp_path / "in.txt").write_text("x", encoding="utf-8")
    with pytest.raises(ValueError), RunRecord("step", tmp_path, {"a": 1}, synthetic=True) as rec:
        rec.add_input(tmp_path / "in.txt")
        raise ValueError("bad")
    d = json.loads((tmp_path / "step.run.json").read_text(encoding="utf-8"))
    assert d["status"] == "FAILED" and "bad" in d["error"] and d["data_kind"] == "SYNTHETIC" and len(d["inputs"][0]["sha256"]) == 64


def test_streamed_cube_and_beam_table(tmp_path):
    from achird_radio.core.image import write_planes
    from achird_radio.core.simulate import noise_image

    b = Beam(20, 15, 30)
    c = noise_image(150.0, 2.0, 40, 5.0, b, 1e-3, 1.4e9 + 1e5 * np.arange(5), seed=1)
    c.write(tmp_path / "a.fits")
    write_planes(tmp_path / "b.fits", c, iter(c.data))
    x, y = read_image(tmp_path / "a.fits"), read_image(tmp_path / "b.fits")
    assert np.array_equal(x.data, y.data) and np.array_equal(x.freq, y.freq) and y.beam == b and y.synthetic and str(x.wcs) == str(y.wcs)
    with pytest.raises(InvalidDataError, match="planes were given"):
        write_planes(tmp_path / "c.fits", c, iter(c.data[:3]))
    assert not (tmp_path / "c.fits").exists() and not (tmp_path / "c.fits.part").exists()
    beams = [Beam(20 + i, 15, 30) for i in range(5)]
    c.replace(beams=beams).write(tmp_path / "d.fits")
    assert [round(q.maj, 3) for q in read_image(tmp_path / "d.fits").beams] == [20, 21, 22, 23, 24]


def test_simulated_noise_and_disc_conserve_what_they_should():
    from achird_radio.core.simulate import noise_image, rotating_disc

    b = Beam(30, 24, 20)
    n = noise_image(10.0, 40.0, 256, 5.0, b, 2e-3, seed=3)
    assert n.data.std() == pytest.approx(2e-3, rel=0.03) and n.synthetic
    v = np.arange(-300, 301, 5.0)
    d = rotating_disc(n, v, 40.0, 30.0, 180.0, 20.0, 60.0, 35.0)
    assert d.sum() * 5 / n.pixels_per_beam == pytest.approx(40.0, rel=0.01)
    assert np.sum(d.sum((1, 2)) * v) / d.sum() == pytest.approx(20.0, abs=1.0)


def test_reads_dysco_compressed_measurement_sets(tmp_path):
    """LOFAR archive data use the Dysco storage manager. The casacore wheels include it."""
    tables = pytest.importorskip("casacore.tables")
    cfg = ms.SimConfig(n_ant=8, n_time=6, freq_hz=tuple(144e6 + 2e5 * np.arange(8)), sefd_noise_jy=1.0)
    ms.simulate_ms(tmp_path / "a.ms", cfg)
    with tables.table(str(tmp_path / "a.ms"), ack=False) as t:
        t.copy(str(tmp_path / "b.ms"), deep=True).close()
    with tables.table(str(tmp_path / "b.ms"), readonly=False, ack=False) as t:
        d = t.getcol("DATA")
        t.removecols("DATA")
        spec = {"dataBitCount": 10, "weightBitCount": 12, "distribution": "TruncatedGaussian", "normalization": "AF", "distributionTruncation": 2.5, "studentTNu": 0.0}
        t.addcols(tables.maketabdesc([tables.makearrcoldesc("DATA", 0j, shape=list(d.shape[1:]), valuetype="complex", options=5)]), {"TYPE": "DyscoStMan", "NAME": "DyscoData", "SPEC": spec})
        t.putcol("DATA", d)
        assert t.getdminfo("DATA")["TYPE"] == "DyscoStMan"
    a, b = (np.concatenate([x.vis for x in ms.iter_blocks(tmp_path / f"{n}.ms")]) for n in "ab")
    e = np.abs(a - b).std() / np.abs(a).std()
    assert 0 < e < 0.05  # the compression is lossy; its noise must stay far below that of the data


def test_windows_paths_in_the_container():
    from achird_radio.core import external as X

    assert X.container_path("C:\\Users\\A B\\x") == "/c/Users/A B/x" and X.container_path("D:\\") == "/d"
    for given, inside in (("msin=C:\\d\\a.ms", "msin=/c/d/a.ms"), ("[C:\\a\\b.ms,D:/c d/e.ms]", "[/c/a/b.ms,/d/c d/e.ms]"), ("https://a.b/c", "https://a.b/c"),
                          ("-temp-dir", "-temp-dir"), ("polygon:1", "polygon:1")):
        assert X.container_argument(given) == inside
    with pytest.raises(ExternalToolError, match="network folder"):
        X.container_path("\\\\server\\share\\x")


def test_container_runs_a_toolbox_command(tmp_path, monkeypatch, capsys):
    import subprocess

    from achird_radio import cli
    from achird_radio.core.external import container_path

    seen = []
    monkeypatch.setattr(subprocess, "call", lambda cmd: seen.extend(cmd) or 3)
    monkeypatch.delenv("ACHIRD_RADIO_CONTAINER", raising=False)
    assert cli.main(["container", "doctor"]) == 1 and "Set ACHIRD_RADIO_CONTAINER" in capsys.readouterr().err and not seen
    monkeypatch.setenv("ACHIRD_RADIO_CONTAINER", "docker:achird-radio:9.9")
    monkeypatch.setenv("MAST_API_TOKEN", "secret")
    monkeypatch.chdir(tmp_path)
    (tmp_path / "elsewhere").mkdir()
    assert cli.main(["container", "workflow", "run", "x", "-w", "runs/a", "-c", str(tmp_path / "elsewhere")]) == 3
    assert seen[seen.index("docker:achird-radio:9.9".partition(":")[2]) + 1:][:6] == ["achird-radio", "workflow", "run", "x", "-w", "runs/a"]
    # the shared candidate database lies outside the current folder, and has to be there in the container too
    db = Path(os.environ["ACHIRD_DB"]).resolve()
    assert f"ACHIRD_DB={container_path(str(db)) if os.name == 'nt' else db}" in seen and any(x.startswith(f"{db.parent}:") for x in seen)
    assert "none" not in seen and "MAST_API_TOKEN" in seen and "secret" not in " ".join(seen)


def test_missing_packages_come_with_advice_that_works(monkeypatch):
    from achird_radio.core import errors as X

    monkeypatch.setattr(X.sys, "platform", "win32")
    assert "achird radio container" in str(X.MissingDependency("casacore", "ms")) and "achird radio container" in str(X.MissingDependency("bdsf", "finding"))
    assert "under Linux" in str(X.MissingDependency("casatools", "casa")) and "[stats]" in str(X.MissingDependency("emcee", "stats"))
    monkeypatch.setattr(X.sys, "platform", "linux")
    monkeypatch.setattr(X.platform, "machine", lambda: "x86_64")
    assert "[ms]" in str(X.MissingDependency("casacore", "ms")) and "[finding]" in str(X.MissingDependency("bdsf", "finding"))


def test_old_name_of_the_toolbox_still_works(tmp_path, monkeypatch):
    from importlib.metadata import distribution

    from achird_radio.core.cache import cache_root
    from achird_radio.core.external import ToolRunner

    commands = {e.name: e.value for e in distribution("achird-radio").entry_points}
    assert commands["achird-radio"] == commands["apdt"] == "achird_radio.cli:main"
    for k in ("CONTAINER", "CONTAINER_MOUNTS", "CACHE_DIR"):
        monkeypatch.delenv(f"ACHIRD_RADIO_{k}", raising=False)
    monkeypatch.setenv("APDT_CONTAINER", "docker:old:1")
    monkeypatch.setenv("APDT_CACHE_DIR", str(tmp_path))
    assert ToolRunner.from_environment().image == "old:1" and cache_root() == tmp_path
    monkeypatch.setenv("ACHIRD_RADIO_CONTAINER", "docker:new:1")
    assert ToolRunner.from_environment().image == "new:1"
