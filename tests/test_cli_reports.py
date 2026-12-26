"""CLI commands and report generation (offline)."""

from __future__ import annotations

import json

import pytest

from achird.cli import main


def run(capsys, *args):
    code = main(list(args) + ["-q"])
    out = capsys.readouterr().out
    return code, out


def test_help_and_version(capsys):
    assert main([]) == 0
    with pytest.raises(SystemExit):
        main(["--version"])


def test_doctor(capsys):
    code, out = run(capsys, "doctor")
    rep = json.loads(out)
    assert rep["status"] in ("OK", "PROBLEMS") and "photutils" in rep["core_packages"]


def test_observatories(capsys):
    code, out = run(capsys, "observatories")
    assert code == 0 and "jwst" in out and "mast" in out


def test_validate_and_inspect(capsys, small_fits):
    code, out = run(capsys, "validate", str(small_fits))
    assert code == 0 and json.loads(out)["data_kind"] == "SYNTHETIC"
    code, out = run(capsys, "inspect", str(small_fits), "--provenance")
    assert json.loads(out)["provenance"]["sha256"]


def test_validate_reports_each_issue_once_and_info_is_not_a_warning(capsys, small_fits):
    code, out = run(capsys, "validate", str(small_fits))
    rep = json.loads(out)
    keys = [(i["severity"], i["code"], i["message"]) for i in rep["issues"]]
    assert len(keys) == len(set(keys))
    if all(i["severity"] == "INFO" for i in rep["issues"]):
        assert rep["status"] == "VALID"


@pytest.mark.parametrize("argv", [["-q", "doctor"], ["doctor", "-q"], ["-v", "doctor"], ["doctor", "-vv"]])
def test_global_flags_before_or_after_command(argv):
    from achird.cli import build_parser

    args = build_parser().parse_args(argv)
    if "-q" in argv:
        assert args.quiet is True
    else:
        assert args.verbose == argv[-1].count("v") if argv[0] == "doctor" else args.verbose == 1


def test_analyze_and_candidates(capsys, tmp_path, small_fits):
    code, out = run(capsys, "discover", str(small_fits), "--out", str(tmp_path / "o"), "--db", str(tmp_path / "c.db"))
    assert code == 0
    code, out = run(capsys, "candidates", "--db", str(tmp_path / "c.db"), "list")
    assert "AC-" in out
    cid = out.splitlines()[1].split()[0]
    code, _ = run(capsys, "candidates", "--db", str(tmp_path / "c.db"), "set-status", cid, "PUBLICATION_READY",
                  "--reason", "x", "--actor", "Emil")
    assert code == 2  # refused, not crashed
    code, _ = run(capsys, "candidates", "--db", str(tmp_path / "c.db"), "note", cid, "first look", "--author", "Emil")
    assert code == 0
    code, out = run(capsys, "candidates", "--db", str(tmp_path / "c.db"), "dossier", cid, "--out", str(tmp_path / "d"))
    assert code == 0 and (tmp_path / "d" / f"{cid}.pdf").exists()
    code, out = run(capsys, "candidates", "--db", str(tmp_path / "c.db"), "report", "--out", str(tmp_path / "r"))
    assert (tmp_path / "r" / "candidate_catalogue.html").exists()


def test_timeseries_spectrum_compare(capsys, tmp_path, demo_dir):
    assert run(capsys, "timeseries", str(demo_dir / "synthetic_lightcurve.fits"), "--out", str(tmp_path / "ts"))[0] == 0
    assert (tmp_path / "ts" / "timeseries_report.pdf").exists()
    assert run(capsys, "spectrum", str(demo_dir / "synthetic_spectrum.fits"), "--out", str(tmp_path / "sp"))[0] == 0
    assert run(capsys, "spectrum", str(demo_dir / "synthetic_cube.fits"), "--out", str(tmp_path / "cu"))[0] == 0
    assert (tmp_path / "cu" / "moment0.fits").exists()
    code, out = run(capsys, "compare", str(demo_dir / "synthetic_field_epoch1.fits"),
                    str(demo_dir / "synthetic_field_epoch2.fits"), "--out", str(tmp_path / "cmp"))
    assert code == 0 and "NEW_IN_EPOCH2" in out


def test_crossmatch_offline_local_table(capsys, tmp_path, candidates_frame):
    candidates_frame.to_csv(tmp_path / "c.csv", index=False)
    candidates_frame.iloc[:1].to_csv(tmp_path / "ref.csv", index=False)
    code, out = run(capsys, "crossmatch", str(tmp_path / "c.csv"), "--out", str(tmp_path / "xm"), "--catalogs", "",
                    "--local", f"ref={tmp_path / 'ref.csv'}")
    assert code == 0 and (tmp_path / "xm" / "crossmatch_report.html").exists()


def test_inject_command(capsys, tmp_path, small_fits):
    code, out = run(capsys, "inject", str(small_fits), "--out", str(tmp_path / "inj"), "--n", "15", "--trials", "1")
    assert code == 0 and (tmp_path / "inj" / "completeness.png").exists()


def test_missing_file_is_a_clean_error(capsys, tmp_path):
    assert main(["analyze", str(tmp_path / "nope.fits"), "--out", str(tmp_path / "o"), "-q"]) == 2


@pytest.mark.slow
def test_full_demo(tmp_path, capsys):
    code, out = run(capsys, "demo", "--out", str(tmp_path / "demo"))
    steps = json.loads(out)
    assert code == 0
    assert steps["epoch_changes"]["NEW_IN_EPOCH2"] >= 1
    assert (tmp_path / "demo" / "analysis_epoch1" / "report.pdf").exists()


def test_network_error_is_a_clean_message(capsys, monkeypatch):
    import achird.cli as cli

    def boom(args):
        raise ConnectionError("archive unreachable")

    monkeypatch.setattr(cli, "cmd_search", boom)
    assert cli.main(["search", "--ra", "1", "--dec", "2", "-q"]) == 3
    assert "network problem" in capsys.readouterr().err


def test_every_command_is_in_the_overview_once():
    from achird.cli import GROUPS, build_parser
    from achird.tools import TOOLS

    p = build_parser()
    commands = next(a.choices for a in p._actions if a.dest == "command")
    listed = [n for _, names in GROUPS for n in names]
    assert sorted(listed) == sorted(commands) and not set(TOOLS) & set(commands)
    assert all(f"\n  {n} " in p.format_help() for n in [*listed, *TOOLS])


def test_sub_tools(capsys, monkeypatch):
    import sys
    import types

    from achird import __version__, tools

    seen = []
    fake = types.ModuleType("fake_tool")
    fake.main = lambda argv, prog: seen.append((prog, argv))
    fake.__spec__ = types.SimpleNamespace(name="fake_tool")
    fake.__version__ = __version__
    monkeypatch.setitem(sys.modules, "fake_tool", fake)
    monkeypatch.setitem(tools.TOOLS, "fake", tools.Tool("Fake", "x", "fake_tool", "pip install fake"))
    assert main(["fake", "run", "--help", "-q"]) == 0 and seen == [("achird fake", ["run", "--help", "-q"])]
    # a sub tool of another version could write to the candidate database in another way
    fake.__version__ = "0.1.0"
    assert main(["fake", "run"]) == 2 and "version 0.1.0, which does not fit" in capsys.readouterr().err and len(seen) == 1
    monkeypatch.setitem(tools.TOOLS, "absent", tools.Tool("Absent", "x", "no_such_module.cli", "pip install absent"))
    assert main(["absent", "doctor"]) == 2 and "Absent is not installed" in capsys.readouterr().err
    assert "pip install absent" in tools.status()["absent"] and "does not fit" in tools.status()["fake"]


def test_discover_keeps_simulated_data_out_of_the_shared_database(tmp_path, small_fits, monkeypatch):
    from pathlib import Path

    from achird.candidates import CandidateStore, shared_db

    monkeypatch.chdir(tmp_path)
    assert main(["discover", str(small_fits), "--out", "sim"]) == 0
    assert len(CandidateStore("sim/achird_candidates.db").list()) and not Path(shared_db()).exists()


def test_add_rows_of_a_table(capsys, tmp_path):
    import pandas as pd

    pd.DataFrame({"ra": [10.0, 20.0], "dec": [1.0, 2.0], "snr": [5.0, 9.0]}).to_csv(tmp_path / "t.csv", index=False)
    db = ["candidates", "--db", str(tmp_path / "c.db")]
    add = [*db, "add", str(tmp_path / "t.csv"), "--reason", "Bright", "--observatory", "LOFAR"]
    assert main([*add, "--max-rows", "1"]) == 2 and "cannot be deleted" in capsys.readouterr().err
    assert main([*add, "--where", "snr > 6"]) == 0 and "1 rows selected, 1 new" in capsys.readouterr().out
    assert main(add) == 0 and "2 rows selected, 1 new" in capsys.readouterr().out
    assert main([*add, "--where", "snr > 100"]) == 0 and "0 rows selected" in capsys.readouterr().out
    assert main([*db, "list"]) == 0
    out = capsys.readouterr().out
    assert out.count("LOFAR") == 2 and "Bright" in out and "9.0" in out
    cid = out.split("AC-")[1].split()[0]
    assert main([*db, "dossier", f"AC-{cid}", "--out", str(tmp_path / "d")]) == 0 and main([*db, "report", "--out", str(tmp_path / "r")]) == 0
