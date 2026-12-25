"""End-to-end runs on simulated data. Every workflow compares its results with the simulated truth and lists the comparisons as checks."""

from __future__ import annotations

import pytest
import yaml

from achird_radio.core.errors import ExternalToolError, InvalidDataError
from achird_radio.workflows import common
from test_checks import live_report

pytest.importorskip("snakemake")

FAST = ["lotss_catalogue", "spectral_line_cube", "faraday_tomography", "radio_multiwavelength", "transient_timedomain"]


def _run(name, path, **settings):
    report = common.run(name, path, settings=settings, cores=2)
    s = common.read_json(path / "summary.json")
    assert report.exists() and s["data_kind"] == "SYNTHETIC" and len(s["checks"]) >= 5
    assert s["passed"], [c for c in s["checks"] if not c["passed"]]
    assert "SYNTHETIC" in report.read_text(encoding="utf-8").upper()
    live = live_report(name, path)  # real data have no truth to compare with, but may never go unchecked
    assert live["data_kind"] == "OBSERVATION" and live["checks"]
    return s


@pytest.mark.slow
@pytest.mark.parametrize("name", FAST)
def test_workflow(name, tmp_path):
    if name == "lotss_catalogue":
        pytest.importorskip("spectral_cube")
    _run(name, tmp_path)


@pytest.mark.slow
def test_lofar_continuum_with_the_built_in_imager(tmp_path):
    """Without WSClean the workflow uses the built-in imager, on a smaller problem."""
    pytest.importorskip("casacore")
    _run("lofar_lta_continuum", tmp_path, imaging={"engine": "builtin"})


def test_restart_runs_only_what_changed(tmp_path):
    common.run("radio_multiwavelength", tmp_path, cores=2)
    before = {p.name: p.stat().st_mtime_ns for p in tmp_path.glob("*/*.run.json")}
    common.run("radio_multiwavelength", tmp_path, cores=2)
    assert before == {p.name: p.stat().st_mtime_ns for p in tmp_path.glob("*/*.run.json")}
    common.run("radio_multiwavelength", tmp_path, settings={"matching": {"radio_match_arcsec": 8.0}}, cores=2)
    changed = {n for n, t in before.items() if t != next(tmp_path.glob(f"*/{n}")).stat().st_mtime_ns}
    assert "acquire.run.json" not in changed and "spectra.run.json" in changed


def test_every_workflow_is_complete():
    names = common.available()
    assert len(names) == 6 and set(FAST) < set(names)
    for n, text in names.items():
        assert len(text) > 20
        cfg = common.default_config(n)
        assert cfg["mode"] == "synthetic" and "seed" in cfg


def test_configuration_errors(tmp_path):
    with pytest.raises(InvalidDataError, match="Unknown setting"):
        common.prepare("lotss_catalogue", tmp_path, settings={"typo": 1})
    with pytest.raises(InvalidDataError, match="Unknown workflow"):
        common.default_config("nothing")
    with pytest.raises(InvalidDataError, match="mode"):
        common.prepare("lotss_catalogue", tmp_path, settings={"mode": "fake"})
    p = common.prepare("transient_timedomain", tmp_path / "a", settings=common.assignments(["pulses.dm_max=300", "seed=4"]))
    c = yaml.safe_load(p.read_text(encoding="utf-8"))
    assert c["pulses"]["dm_max"] == 300 and c["seed"] == 4


def test_paths_are_relative_to_where_the_user_is(tmp_path, monkeypatch):
    (tmp_path / "here").mkdir()
    (tmp_path / "here/a.fits").touch()
    (tmp_path / "here/c.yaml").write_text("data:\n  cube: a.fits\n", encoding="utf-8")
    monkeypatch.chdir(tmp_path / "here")
    want = str(tmp_path / "here/a.fits")
    c = yaml.safe_load(common.prepare("transient_timedomain", tmp_path / "w1", settings={"data": {"images": ["a.fits", "missing.fits"]}}).read_text(encoding="utf-8"))
    assert c["data"]["images"] == [want, "missing.fits"]
    monkeypatch.chdir(tmp_path)
    c = yaml.safe_load(common.prepare("spectral_line_cube", tmp_path / "w2", config="here/c.yaml").read_text(encoding="utf-8"))
    assert c["data"]["cube"] == want


def test_apertif_target_needs_a_velocity(tmp_path):
    from achird_radio.core.errors import InvalidDataError
    from achird_radio.workflows.spectral_line_cube import steps

    cfg = yaml.safe_load(common.prepare("spectral_line_cube", tmp_path, settings={"mode": "live", "data": {"apertif_target": [35.0, 42.3]}}).read_text(encoding="utf-8"))
    with pytest.raises(InvalidDataError, match="apertif_velocity_km_s"):
        steps.acquire(cfg, tmp_path / "data/input.json")


def test_numbers_without_a_sign_in_the_exponent(tmp_path):
    assert common.assignments(["line.rest_freq_hz=230.538e9", "x=1e-3", "y=[1e3, abc]", "z=e12"]) == {"line": {"rest_freq_hz": 230.538e9}, "x": 1e-3, "y": [1e3, "abc"], "z": "e12"}
    (tmp_path / "c.yaml").write_text("line:\n  rest_freq_hz: 115.271e9\n", encoding="utf-8")
    c = yaml.safe_load(common.prepare("spectral_line_cube", tmp_path / "w", config=tmp_path / "c.yaml").read_text(encoding="utf-8"))
    assert c["line"]["rest_freq_hz"] == 115.271e9


def test_failed_step_names_the_log(tmp_path):
    with pytest.raises(ExternalToolError, match="snakemake.log"):
        common.run("transient_timedomain", tmp_path, settings={"mode": "live"}, cores=1)
