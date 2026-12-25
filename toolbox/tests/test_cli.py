from __future__ import annotations

import numpy as np
import pytest
from astropy.table import Table

from achird_radio import bench, cli
from achird_radio.core.image import Beam
from achird_radio.core.simulate import convolve, noise_image


def test_archives_and_workflows_are_listed(capsys):
    assert cli.main(["archives"]) == 0
    out = capsys.readouterr().out
    assert all(k in out for k in ("astron_vo", "alma", "eso", "heasarc", "casda"))
    assert cli.main(["workflow", "list"]) == 0
    assert "lofar_lta_continuum" in capsys.readouterr().out
    assert cli.main(["workflow", "show", "lotss_catalogue"]) == 0
    assert "mode: synthetic" in capsys.readouterr().out


def test_errors_are_one_line(capsys, tmp_path):
    assert cli.main(["workflow", "run", "nothing", "-w", str(tmp_path)]) == 1
    err = capsys.readouterr().err
    assert err.startswith("achird-radio: Unknown workflow") and "Traceback" not in err
    assert cli.main(["catalog", "nvss", "1,2", "--where", "x > 1"]) == 1


def test_target():
    assert cli._target("150.1,-2.5") == (150.1, -2.5) and cli._target("NGC 891") == "NGC 891" and cli._target("a,b") == "a,b"


def test_find_writes_a_catalogue(tmp_path, capsys):
    img = noise_image(180.0, 50.0, 200, 1.5, Beam(6.0, 6.0, 0.0), 1e-4, 144e6, 0)
    m = np.zeros((200, 200))
    m[[50, 120, 160], [60, 140, 40]] = 5e-3
    img.data = img.data + convolve(m, img)
    p = img.write(tmp_path / "a.fits")
    assert cli.main(["find", str(p), str(tmp_path / "c.ecsv"), "--engine", "builtin"]) == 0
    assert len(Table.read(tmp_path / "c.ecsv")) == 3


def test_doctor_and_bench(capsys, tmp_path):
    assert cli.main(["doctor"]) == 0
    assert "compiled kernels" in capsys.readouterr().out
    t = bench.run(["rm_synthesis"])
    assert t["million_per_s"][0] > 1
    assert bench.estimate(1.0, 3.6e9) == pytest.approx(1.0)
