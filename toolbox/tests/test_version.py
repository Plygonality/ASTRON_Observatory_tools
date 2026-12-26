"""Achird Radio has the version of ACHIRD. The other places where the version is written are checked in tests/test_version.py of the repository."""

from importlib.metadata import requires, version

import achird

import achird_radio


def test_one_version():
    assert achird_radio.__version__ == achird.__version__ == version("achird-radio")
    assert f"achird=={achird.__version__}" in requires("achird-radio")  # so that pip cannot combine it with another ACHIRD
