"""The finds of a workflow run in ACHIRD's candidate database."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from achird.candidates import CandidateStore
from achird.core.provenance import sha256_file
from astropy.table import Table

from achird_radio import cli
from achird_radio.core.errors import AchirdError, InvalidDataError
from achird_radio.core.image import Beam
from achird_radio.core.simulate import noise_image
from achird_radio.time_domain import filterbank, singlepulse
from achird_radio.workflows import candidates


@pytest.fixture
def run(tmp_path):
    """A finished run on "real" data: three images with a transient and a variable source, and a recording with two pulses."""
    work = tmp_path / "run"
    for d in ("data", "images", "pulses"):
        (work / d).mkdir(parents=True)
    images = []
    for k in range(3):
        im = noise_image(210.0, 50.0, 64, 4.0, Beam(18.0, 14.0, 30.0), 1e-3, 1.4e9, k)
        im.header.pop("SYNTHET", None)
        im.header["TELESCOP"] = "WSRT"
        images.append(str(im.write(tmp_path / f"epoch{k}.fits")))
    fb = singlepulse.simulate(n_time=256, seed=1)
    fb.header.update(synthetic=False, source_name="FIELD")
    fb.data[:] = np.clip(fb.data, 0, 255)
    fb.tstart_mjd = 60000.0
    beam = str(filterbank.write_sigproc(tmp_path / "beam.fil", fb))

    def put(name, data):
        (work / name).write_text(json.dumps(data))

    put("data/input.json", {"images": images, "beamformed": [beam], "mjd": [1.0, 2.0, 3.0], "truth": None})
    put("data/acquire.run.json", {"inputs": [{"path": p, "sha256": sha256_file(p)[0]} for p in [*images, beam]]})
    put("images/images.run.json", {"finished_utc": "A"})
    put("pulses/pulses.run.json", {"finished_utc": "B"})
    check = {"value": 1.0, "low": 0, "high": 1, "note": ""}
    put("summary.json", {"data_kind": "OBSERVATION", "status": "failed", "checks": [{"name": "median reduced chi-squared", "ran": True, "passed": True, **check}, {"name": "candidates in time-reversed data", "ran": True, "passed": False, **check}]})
    Table({"ra": [210.01], "dec": [50.01], "epoch": [1], "mjd": [2.0], "peak_flux": [0.012], "e_peak_flux": [0.001], "snr": [12.0], "flag": [0], "n_epochs_detected": [1], "max_other_snr": [1.1]}).write(work / "images/transient_candidates.ecsv")
    Table({"source_id": ["A", "B"], "ra": [210.0, 210.02], "dec": [50.0, 50.02], "n_epoch": [3, 3], "eta": [1.0, 30.0], "m_debiased": [0.0, 0.3], "max_snr": [20.0, 40.0], "variable": [False, True]}).write(work / "images/variability.ecsv")
    Table({"source_id": ["A"] * 3 + ["B"] * 3, "mjd": [1.0, 2.0, 3.0] * 2, "flux_jy": np.arange(6.0), "e_flux_jy": np.ones(6)}).write(work / "images/light_curves.ecsv")
    Table({"dm": [557.0, 100.0], "time_s": [9.0, 3.0], "width_s": [0.006, 0.002], "snr": [22.0, 7.5], "file": ["beam.fil"] * 2}).write(work / "pulses/pulses.ecsv")
    return work


def test_finds_of_a_run(run, tmp_path):
    transient, variable, *pulses = candidates.collect(run)
    assert (transient.source_file, transient.observatory, transient.filter, transient.ra, transient.snr) == ("epoch1.fits", "WSRT", "1400 MHz", 210.01, 12.0)
    assert "1 of 3 epochs" in transient.reason and "12.00 mJy/beam" in transient.reason and transient.flags == ""
    assert variable.row["source_id"] == "B" and "30 percent" in variable.reason
    assert [p["flux_jy"] for p in variable.evidence[1][2]["light_curve"]] == [3, 4, 5] and variable.evidence[1][0] == "time_domain"
    # a pulse has no position of its own, and carries the check that failed in its search
    assert len(pulses) == 2 and all(p.ra is None and p.flags == "failed check: candidates in time-reversed data" for p in pulses)
    assert pulses[0].row["mjd"] == pytest.approx(60000 + 9 / 86400)
    # no download record belongs to these files, so nothing proves that they are observations
    assert {f.data_kind.value for f in (transient, variable, *pulses)} == {"UNVERIFIED"}

    done, db = candidates.register(run, tmp_path / "all.db")
    assert [n for _, n in done] == [True] * 4 and [n for _, n in candidates.register(run, db)[0]] == [False] * 4
    store = CandidateStore(db)
    assert len(store.list()) == 4 and set(store.list()["status"]) == {"DETECTED"}
    assert len(store.get(done[0][0])["detections"]) == 1


def test_downloaded_and_simulated_files_are_told_apart(run):
    given = json.loads((run / "data/input.json").read_text())
    p = Path(given["images"][1])
    p.with_name(p.name + ".achird.json").write_text(json.dumps({"sha256": sha256_file(p)[0], "archive": "ASTRON VO", "archive_id": "x"}))
    assert candidates.collect(run)[0].data_kind == "OBSERVATION"
    # an image that says it is simulated stays that way, also when somebody runs the workflow on it as real data
    im = noise_image(210.0, 50.0, 64, 4.0, Beam(18.0, 14.0, 30.0), 1e-3, 1.4e9, 1)
    im.write(p)
    assert candidates.collect(run)[0].data_kind == "SYNTHETIC"
    # files that were moved away do not stop anything
    p.unlink()
    assert candidates.collect(run)[0].observatory == ""


def test_too_many_finds_are_refused(run, tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(candidates, "TOO_MANY", 3)
    with pytest.raises(InvalidDataError, match="nothing can be deleted"):
        candidates.register(run, tmp_path / "all.db")
    assert not (tmp_path / "all.db").exists()
    assert cli.main(["candidates", str(run), "--db", str(tmp_path / "all.db"), "--all"]) == 0 and "4 of them new" in capsys.readouterr().out


def test_other_folders(run, tmp_path, capsys):
    with pytest.raises(InvalidDataError, match="no finished workflow run"):
        candidates.collect(tmp_path)
    (tmp_path / "other").mkdir()
    (tmp_path / "other/summary.json").write_text(json.dumps({"data_kind": "OBSERVATION", "checks": []}))
    assert cli.main(["candidates", str(tmp_path / "other"), "--db", str(tmp_path / "x.db")]) == 0 and "achird candidates add" in capsys.readouterr().out
    assert not (tmp_path / "x.db").exists()
    (tmp_path / "bad.db").write_text("no database " * 200)
    with pytest.raises(AchirdError, match="could not be written"):
        candidates.register(run, tmp_path / "bad.db")


def test_where_a_workflow_puts_its_candidates(run, tmp_path, monkeypatch, capsys):
    from achird.candidates import shared_db

    from achird_radio.workflows import common

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(common, "run", lambda *a: run / "report.md")
    go = ["workflow", "run", "transient_timedomain", "-w", str(run)]
    assert cli.main([*go, "--no-db"]) == 2 and not Path(shared_db()).exists()
    assert cli.main(go) == 2 and len(CandidateStore(shared_db()).list()) == 4
    # finds in simulated data stay in the folder of the run, unless somebody asks for something else
    s = json.loads((run / "summary.json").read_text())
    (run / "summary.json").write_text(json.dumps({**s, "data_kind": "SYNTHETIC"}))
    monkeypatch.setenv("ACHIRD_DB", str(tmp_path / "other.db"))
    capsys.readouterr()
    assert cli.main(go) == 2 and "achird_candidates.db, 4 of them new" in capsys.readouterr().out and not Path("other.db").exists()
    assert set(CandidateStore(run / "achird_candidates.db").list()["data_kind"]) == {"SYNTHETIC"}
    assert cli.main([*go, "--db", "try.db"]) == 2 and len(CandidateStore("try.db").list()) == 4


def test_name_in_messages(capsys):
    assert cli.main(["workflow", "show", "nothing"], prog="achird radio") == 1 and capsys.readouterr().err.startswith("achird radio: ")
