from __future__ import annotations

import os

import pytest

from achird_radio.core.errors import MissingDependency
from achird_radio.core.external import ToolRunner


def _skip_without_casacore():
    """Skip a test that needs Measurement Sets where python-casacore cannot be installed from PyPI, such as macOS. All other errors pass through."""
    try:
        return (yield)
    except MissingDependency as exc:
        if "casacore" in str(exc):
            pytest.skip("python-casacore is not installed")
        raise


@pytest.hookimpl(wrapper=True)
def pytest_runtest_setup(item):
    return (yield from _skip_without_casacore())


@pytest.hookimpl(wrapper=True)
def pytest_runtest_call(item):
    return (yield from _skip_without_casacore())


@pytest.fixture(autouse=True)
def _isolated_cache(tmp_path_factory, monkeypatch):
    """No test reads or writes the user's cache or candidate database."""
    monkeypatch.setenv("ACHIRD_DB", str(tmp_path_factory.mktemp("db") / "candidates.db"))
    monkeypatch.setenv("ACHIRD_RADIO_CACHE_DIR", str(tmp_path_factory.mktemp("cache")))


@pytest.fixture(scope="session")
def runner() -> ToolRunner:
    r = ToolRunner.from_environment()
    if not r.available("wsclean"):
        if os.environ.get("ACHIRD_RADIO_REQUIRE_WSCLEAN"):  # set in CI, so these tests cannot be skipped there unnoticed
            pytest.fail("ACHIRD_RADIO_REQUIRE_WSCLEAN is set, but WSClean does not start.")
        pytest.skip("WSClean is not available; set ACHIRD_RADIO_CONTAINER to run these tests")
    return r
