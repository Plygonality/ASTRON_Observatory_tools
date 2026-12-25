"""Cross-matching with injected (mocked) catalogue services; no network."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from astropy.table import Table

from achird.core.vocabulary import MatchStatus
from achird.crossmatch import (
    MatchSettings,
    crossmatch,
    custom_vizier,
    get_spec,
    match_candidate,
    normalise_table,
)


def _gaia_fetch(spec, ra, dec, radius):
    if spec.key == "simbad":
        raise TimeoutError("simulated outage")
    if abs(ra - 150.0) < 1e-9:  # star moving 100 mas/yr in RA: 0.8" between 2016 and 2024
        return Table({"RA_ICRS": [150.0 - 0.8 / 3600 / np.cos(np.radians(2.0))], "DE_ICRS": [2.0],
                      "e_RA_ICRS": [0.05], "e_DE_ICRS": [0.05], "pmRA": [100.0], "pmDE": [0.0], "Source": [1], "Gmag": [15.0]})
    if abs(ra - 150.01) < 1e-9:
        return Table({"RA_ICRS": [150.01 + 0.1 / 3600, 150.01 - 0.12 / 3600], "DE_ICRS": [2.0, 2.0],
                      "e_RA_ICRS": [0.1, 0.1], "e_DE_ICRS": [0.1, 0.1], "pmRA": [np.nan, np.nan], "pmDE": [np.nan, np.nan],
                      "Source": [2, 3], "Gmag": [18.0, 18.5]})
    return None


def test_statuses_and_proper_motion(candidates_frame):
    xm = crossmatch(candidates_frame, ["gaia_dr3", "simbad"], obs_epoch=2024.0, fetcher=_gaia_fetch)
    s = xm["summary"].set_index(["catalog", "candidate_index"])
    assert s.loc[("gaia_dr3", 0), "status"] == MatchStatus.MATCHED
    assert s.loc[("gaia_dr3", 0), "separation_arcsec"] < 0.01
    assert s.loc[("gaia_dr3", 0), "pm_status"].startswith("PROPAGATED")
    assert s.loc[("gaia_dr3", 1), "status"] == MatchStatus.AMBIGUOUS
    assert s.loc[("gaia_dr3", 2), "status"] == MatchStatus.NO_MATCH
    assert (xm["summary"].query("catalog == 'simbad'")["status"] == MatchStatus.QUERY_FAILED).all()
    assert "not evidence of novelty" in xm["interpretation"]


def test_without_epoch_pm_widens_radius(candidates_frame):
    xm = crossmatch(candidates_frame.iloc[:1], ["gaia_dr3"], obs_epoch=None, fetcher=_gaia_fetch)
    row = xm["summary"].iloc[0]
    assert row["status"] == MatchStatus.MATCHED and row["pm_status"] == "EPOCH_UNKNOWN"


def test_footprint_and_missing_coordinates():
    cands = pd.DataFrame({"ra": [10.0, np.nan], "dec": [-60.0, np.nan], "pos_err_arcsec": [0.1, 0.1]})
    xm = crossmatch(cands, ["ps1"], fetcher=lambda *a: None)
    assert list(xm["summary"]["status"]) == [MatchStatus.NOT_COVERED, MatchStatus.NO_COORDINATES]


def test_unknown_footprint_empty_field_is_explained():
    spec = get_spec("sdss_dr16")
    row, _ = match_candidate(150.0, 2.0, 0.1, normalise_table([], spec), spec)
    assert row["status"] == MatchStatus.NO_MATCH and "outside the survey" in row["note"]


def test_assumed_errors_and_sexagesimal_columns():
    spec = get_spec("nvss")
    t = Table({"RAJ2000": ["10 00 00.00"], "DEJ2000": ["+02 00 00.0"], "NVSS": ["J100000+020000"], "S1.4": [12.0]})
    df = normalise_table(t, spec)
    assert df["ra"].iloc[0] == pytest.approx(150.0) and df["pos_err_source"].iloc[0] == "ASSUMED"


def test_chance_probability_reported(candidates_frame):
    xm = crossmatch(candidates_frame.iloc[:1], ["gaia_dr3"], obs_epoch=2024.0, fetcher=_gaia_fetch, field_radius_arcsec=30)
    assert 0 <= xm["summary"].iloc[0]["p_chance"] < 0.01


def test_local_catalogue_offline(candidates_frame):
    from achird.crossmatch import local_catalog

    spec = local_catalog("mylist", default_err_arcsec=0.5)
    table = pd.DataFrame({"ra": [150.02], "dec": [2.0001]})
    xm = crossmatch(candidates_frame, [spec], local_tables={"mylist": table})
    assert xm["summary"].iloc[2]["status"] == MatchStatus.MATCHED


def test_cache_round_trip(tmp_path, monkeypatch):
    from achird.crossmatch import services

    monkeypatch.setenv("ACHIRD_CACHE_DIR", str(tmp_path))
    calls = {"n": 0}

    def live(spec, ra, dec, r):
        calls["n"] += 1
        return _gaia_fetch(spec, ra, dec, r)

    monkeypatch.setattr(services, "live_fetch", live)
    spec = get_spec("gaia_dr3")
    t1, m1 = services.cached_fetch(spec, 150.0, 2.0, 30.0)
    t2, m2 = services.cached_fetch(spec, 150.0, 2.0, 30.0)
    assert calls["n"] == 1 and m2["from_cache"] and len(t2) == len(t1)


def test_custom_vizier_spec():
    spec = custom_vizier("IX/99/test", key="xtest", regime="x-ray", default_err_arcsec=2.0)
    assert spec.service == "vizier" and spec.covers(0.0) == "UNKNOWN"


def test_candidate_limit(candidates_frame):
    from achird.core.errors import ArchiveError

    with pytest.raises(ArchiveError):
        crossmatch(candidates_frame, ["gaia_dr3"], fetcher=_gaia_fetch, max_candidates=2)


def test_settings_n_sigma(candidates_frame):
    tight = crossmatch(candidates_frame.iloc[1:2], ["gaia_dr3"], fetcher=_gaia_fetch, settings=MatchSettings(n_sigma=0.5))
    assert tight["summary"].iloc[0]["status"] in (MatchStatus.NO_MATCH, MatchStatus.MATCHED)
