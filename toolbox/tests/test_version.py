"""One release, one version number, everywhere it is written."""

from __future__ import annotations

import re
from importlib.metadata import version
from pathlib import Path

import pytest
import yaml

import achird_radio

ROOT = Path(__file__).parents[1]


def _found(path: str, pattern: str) -> str:
    m = re.search(pattern, (ROOT / path).read_text(encoding="utf-8"), re.M)
    assert m, f"{path} has no version"
    return m[1]


def test_versions_agree():
    v = achird_radio.__version__
    assert version("achird-radio") == v
    assert _found("pyproject.toml", r'^version = "([^"]+)"') == v
    assert _found("CHANGELOG.md", r"^## \[?(\d+\.\d+\.\d+)") == v
    assert str(yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))["version"]) == v
    assert _found("containers/Dockerfile", r'image\.version="([^"]+)"') == v
    assert _found("containers/achird-radio.def", r"^\s*org\.opencontainers\.image\.version (\S+)") == v


def test_release_is_0_1_0():
    if achird_radio.__version__.startswith("0.1."):
        assert achird_radio.__version__ == "0.1.0"
    else:
        pytest.skip("later release")


def test_release_notes_name_the_files_of_this_version():
    notes = (ROOT / "RELEASE_NOTES.md").read_text(encoding="utf-8")
    core = re.search(r'^version = "([^"]+)"', (ROOT.parent / "pyproject.toml").read_text(encoding="utf-8"), re.M)[1]
    assert f"achird_radio-{achird_radio.__version__}-cp312-cp312-win_amd64.whl" in notes and f"achird-{core}-py3-none-any.whl" in notes
    assert set(re.findall(r"toolbox-v(\d+\.\d+\.\d+)", notes)) == {achird_radio.__version__}
