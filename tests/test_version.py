"""One release, one version number for ACHIRD and all its sub tools, everywhere it is written."""

from __future__ import annotations

import re
from pathlib import Path

import yaml

import achird
from achird import transient_hunter

ROOT = Path(__file__).parents[1]


def _text(path: str) -> str:
    return (ROOT / path).read_text(encoding="utf-8")


def _found(path: str, pattern: str) -> str:
    m = re.search(pattern, _text(path), re.M)
    assert m, f"{path} has no version"
    return m[1]


def test_versions_agree():
    v = achird.__version__
    assert transient_hunter.__version__ == v
    assert _found("pyproject.toml", r'^version = "([^"]+)"') == v
    assert _found("CHANGELOG.md", r"^## \[(\d+\.\d+\.\d+)\]") == v
    assert str(yaml.safe_load(_text("CITATION.cff"))["version"]) == v
    assert _found("toolbox/pyproject.toml", r'^version = "([^"]+)"') == _found("toolbox/pyproject.toml", r'"achird==([^"]+)"') == v
    assert _found("toolbox/src/achird_radio/__init__.py", r'^__version__ = "([^"]+)"') == v
    assert _found("toolbox/containers/Dockerfile", r'image\.version="([^"]+)"') == v
    assert _found("toolbox/containers/achird-radio.def", r"^\s*org\.opencontainers\.image\.version (\S+)") == v


def test_release_notes_name_the_files_of_this_version():
    v, notes = achird.__version__, _text("RELEASE_NOTES.md")
    assert set(re.findall(r"achird-(\d[\d.]*\d)-py3", notes)) == set(re.findall(r"achird_radio-(\d[\d.]*\d)-cp", notes)) == {v}
    assert set(re.findall(r"(?:blob/|-b )v(\d+\.\d+\.\d+)", notes)) == {v}
