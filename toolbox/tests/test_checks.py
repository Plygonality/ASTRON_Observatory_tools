"""A result may only count as checked when its checks ran."""

from __future__ import annotations

import argparse
import importlib
import json

import numpy as np
import pytest
import yaml

from achird_radio import cli
from achird_radio.spectral import cube as C
from achird_radio.workflows import common
from achird_radio.workflows.common import Report


def _summary(tmp_path, *checks, synthetic=False):
    r = Report("Test", synthetic)
    for c in checks:
        r.not_run(*c) if len(c) == 2 else r.check(*c)
    text = r.write(tmp_path).read_text(encoding="utf-8")
    return json.loads((tmp_path / "summary.json").read_text(encoding="utf-8")), text


def test_no_checks_is_not_a_pass(tmp_path):
    s, text = _summary(tmp_path)
    assert s["status"] == "incomplete" and s["passed"] is False and "No check ran" in text


def test_a_check_that_did_not_run_is_not_a_pass(tmp_path):
    s, text = _summary(tmp_path, ("good", 1.0, 0, 2), ("skipped", "too few channels"))
    assert s["status"] == "incomplete" and s["passed"] is False and [c["ran"] for c in s["checks"]] == [True, False]
    assert "**NOT RUN**" in text and "too few channels" in text and "not fully checked" in text


def test_failed_and_passed(tmp_path):
    assert _summary(tmp_path, ("bad", 3.0, 0, 2), ("skipped", "reason"))[0]["status"] == "failed"
    assert _summary(tmp_path, ("nan", float("nan"), 0, 2))[0]["status"] == "failed"
    s, text = _summary(tmp_path, ("good", 1.0, 0, 2))
    assert s["status"] == "passed" and s["passed"] is True and "cannot show that a result is right" in text


@pytest.mark.parametrize("checks,code,words", [([("good", 1.0, 0, 2)], 0, "All 1 checks passed"), ([("bad", 3.0, 0, 2)], 2, "FAILED"), ([("good", 1.0, 0, 2), ("skipped", "why")], 3, "NOT RUN"), ([], 3, "NO CHECK RAN")])
def test_the_command_says_what_happened(tmp_path, monkeypatch, capsys, checks, code, words):
    _summary(tmp_path, *checks)
    monkeypatch.setattr(common, "run", lambda *a, **k: tmp_path / "report.md")
    a = argparse.Namespace(action="run", name="x", workdir=str(tmp_path), set=None, config=None, cores=1, dry_run=False, snakemake=None, db=None, no_db=False)
    assert cli.workflow(a) == code
    out = capsys.readouterr().out
    assert words in out and (code == 0) == ("checks passed" in out)


def _edge_noise(path):
    """The simulated cube with noise that grows towards the edge, like an image that was corrected for the primary beam."""
    from achird_radio.core.image import read_image

    c = read_image(path)
    yy, xx = np.indices(c.data.shape[1:]) - np.array(c.data.shape[1:])[:, None, None] / 2
    r = np.hypot(yy, xx)
    gain = np.where(r < 70, np.exp(r**2 / (2 * 42.0**2)), np.nan)  # four times the noise at the edge
    extra = np.random.default_rng(5).normal(0, float(np.nanmedian(C.channel_rms(c))), c.data.shape)
    from scipy.ndimage import gaussian_filter

    s = c.beam.maj * 0.4247 / c.pixel_scale[0]
    extra = gaussian_filter(extra, (0, s, s))
    extra *= float(np.nanmedian(C.channel_rms(c))) / extra.std()
    return c.replace(data=np.where(np.isfinite(gain), np.asarray(c.data) + extra * np.sqrt(np.maximum(gain**2 - 1, 0)), np.nan).astype(np.float32))


def _cube_run(tmp_path, monkeypatch, uniform, change=_edge_noise):
    from achird_radio.workflows.spectral_line_cube import steps as S

    cfg = yaml.safe_load(common.prepare("spectral_line_cube", tmp_path, settings={"line": {"velocity_range_kms": [1200, 1640]}, "flux": {"injections": 0}}).read_text(encoding="utf-8"))
    for d in ("data", "line", "moments", "measure"):
        (tmp_path / d).mkdir(exist_ok=True)
    S.acquire(cfg, tmp_path / "data/acquire.run.json")
    cube = json.loads((tmp_path / "data/input.json").read_text(encoding="utf-8"))["cube"]
    noisy = change(cube).write(tmp_path / "data/noisy.fits")
    (tmp_path / "data/input.json").write_text(json.dumps({"cube": str(noisy)}), encoding="utf-8")
    if uniform:  # the mistake of the first version: one noise value for the whole field
        monkeypatch.setattr(C, "noise_model", lambda c, *a, **k: C.NoiseModel(C.channel_rms(c)))
    S.subtract_continuum(cfg, tmp_path / "data/acquire.run.json", tmp_path / "line/contsub.run.json")
    S.moments(cfg, tmp_path / "line/line.fits", tmp_path / "moments/moments.run.json")
    S.measure(cfg, tmp_path / "line/line.fits", tmp_path / "moments/mask.fits", tmp_path / "measure/measure.run.json")
    S.report({**cfg, "mode": "live"}, tmp_path)
    return cfg, common.read_json(tmp_path / "summary.json")


def test_edge_noise_is_handled_by_the_noise_model(tmp_path, monkeypatch):
    s = _cube_run(tmp_path, monkeypatch, uniform=False)[1]
    assert next(c for c in s["checks"] if c["name"].startswith("noise in the outer third"))["passed"]


def test_a_wrong_noise_model_cannot_pass(tmp_path, monkeypatch):
    s = _cube_run(tmp_path, monkeypatch, uniform=True)[1]
    c = next(c for c in s["checks"] if c["name"].startswith("noise in the outer third"))
    assert s["status"] == "failed" and c["value"] > 1.5


def test_a_mask_without_free_channels_cannot_pass(tmp_path, monkeypatch):
    """The case that version 0.1.0 first reported as "All checks passed"."""
    from achird_radio.core.image import read_image
    from achird_radio.workflows.spectral_line_cube import steps as S

    cfg = _cube_run(tmp_path, monkeypatch, uniform=False)[0]
    m = read_image(tmp_path / "moments/mask.fits")
    full = m.replace(data=np.ones(m.data.shape, np.float32)).write(tmp_path / "moments/full.fits")  # a new file: Windows does not replace one that is still open
    S.measure(cfg, tmp_path / "line/line.fits", full, tmp_path / "measure/measure.run.json")
    S.report({**cfg, "mode": "live"}, tmp_path)
    s = common.read_json(tmp_path / "summary.json")
    assert s["passed"] is False and any(not c["ran"] and "Fewer than 10 channels" in c["note"] for c in s["checks"])


def _artefacts(path):
    """Rings around the galaxy in the channels with the line, as sidelobes or missing short spacings make them."""
    from achird_radio.core.image import read_image

    c = read_image(path)
    yy, xx = np.indices(c.data.shape[1:]) - np.array(c.data.shape[1:])[:, None, None] / 2
    line = np.abs(C.velocity(c) - 1420) < 170
    return c.replace(data=(np.asarray(c.data) + 3e-3 * np.sin(np.hypot(yy, xx) / 3) * line[:, None, None]).astype(np.float32))


def test_artefacts_around_the_emission_cannot_pass(tmp_path, monkeypatch):
    s = _cube_run(tmp_path, monkeypatch, uniform=False, change=_artefacts)[1]
    c = next(c for c in s["checks"] if c["name"].startswith("noise in line channels"))
    assert s["status"] == "failed" and not c["passed"] and c["value"] > 1.15
    assert "Not reliable" in (tmp_path / "report.md").read_text(encoding="utf-8")


def live_report(name, path):
    """The report that the same measurements would give for real data."""
    cfg = yaml.safe_load((path / "config.yaml").read_text(encoding="utf-8"))
    importlib.import_module(f"achird_radio.workflows.{name}.steps").report({**cfg, "mode": "live"}, path)
    return common.read_json(path / "summary.json")
