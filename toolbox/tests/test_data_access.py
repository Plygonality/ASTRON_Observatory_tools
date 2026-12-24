"""Offline tests of the archive clients. The services are replaced by small fakes; nothing here shows that a live service accepts a query."""

from __future__ import annotations

import io
import re
import tarfile

import numpy as np
import pytest
from astropy.table import MaskedColumn, Table

from apdt.core.errors import ArchiveError, AuthenticationRequired, InvalidDataError
from apdt.data_access import (
    apertif,
    astron_vo,
    catalogs,
    lofar_surveys,
    lta,
    radio,
    registry,
    retrieve,
    space,
    tap,
    unified,
    vo,
)


class FakeTap:
    """Records queries and answers from a list of (regex, table) pairs."""

    def __init__(self, *answers, overflow=False, fail=None):
        self.answers, self.overflow, self.fail, self.queries = answers, overflow, list(fail or []), []

    def search(self, adql, **kw):
        self.queries.append(adql)
        if self.fail:
            raise self.fail.pop(0)
        for pat, t in self.answers:
            if re.search(pat, adql):
                return Result(t, self.overflow)
        raise AssertionError(f"unexpected query {adql}")


class Result:
    def __init__(self, t, overflow):
        self.t = t
        info = type("I", (), {"name": "QUERY_STATUS", "value": "OVERFLOW" if overflow else "OK"})
        self.votable = type("V", (), {"resources": [type("R", (), {"infos": [info]})], "infos": []})

    def to_table(self):
        return self.t.copy()


def client(key, *answers, **kw):
    f = FakeTap(*answers, **kw)
    return tap.TapClient(key, service=f), f


def lotss_table():
    t = Table({"source_name": ["ILTJ120000.00+450000.0", "b"], "ra": [180.0, 180.01], "e_ra": [0.1, 0.2], "dec": [45.0, 45.01], "e_dec": [0.1, 0.2],
               "total_flux": [10.0, 1.0], "e_total_flux": [0.2, 0.1], "peak_flux": [9.0, 0.9], "e_peak_flux": [0.1, 0.1], "majax": [6.5, 7.0], "minax": [6.1, 6.0],
               "pa": [10.0, 20.0], "isl_rms": [0.09, 0.08]})
    for c, un in dict(ra="deg", dec="deg", e_ra="arcsec", e_dec="arcsec", total_flux="mJy", e_total_flux="mJy", peak_flux="mJy/beam", e_peak_flux="mJy/beam",
                      majax="arcsec", minax="arcsec", pa="deg", isl_rms="mJy/beam").items():
        t[c].unit = un
    return t


# ---- registry

def test_registry_covers_the_requested_archives_and_is_consistent():
    assert {"astron_vo", "lofar_lta", "lofar_surveys", "apertif", "nrao", "alma", "casda", "atoa", "meerkat", "gmrt", "emerlin", "mast", "eso", "heasarc", "gaia",
            "vizier", "irsa", "sdss", "chandra", "xmm"} <= set(registry.ARCHIVES)
    import importlib

    for a in registry.ARCHIVES.values():
        importlib.import_module(f"apdt.data_access.{a.client}")
        assert a.evidence in ("documented", "client", "unconfirmed")
        assert a.portal.startswith("https://") and (a.tap is None or a.tap.startswith("https://"))
        assert a.max_parallel <= 4
        assert a.tap or a.note or a.key in ("lofar_surveys", "mast", "sdss")
    with pytest.raises(InvalidDataError, match="Unknown archive"):
        registry.get("nope")


# ---- ADQL and TAP

@pytest.mark.parametrize("bad", ["a; DROP TABLE x", "ra) OR (1=1", 'x"y', "a b", "", "1abc", "a..b"])
def test_names_cannot_inject(bad):
    with pytest.raises(InvalidDataError):
        tap.adql_name(bad)


def test_adql_building():
    assert tap.adql_string("O'Neil' OR '1'='1") == "'O''Neil'' OR ''1''=''1'"
    assert tap.adql_name('"II/246/out"') == '"II/246/out"'
    q = tap.select("lotss_dr3.main_sources", ["ra", "dec"], [tap.cone(-10, 45, 0.5)], 10, "total_flux desc")
    assert q == ("SELECT TOP 10 ra, dec FROM lotss_dr3.main_sources WHERE (1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 350.0, 45.0, 0.5))) "
                 "ORDER BY total_flux DESC")
    for bad in (dict(ra=0, dec=91, radius_deg=1), dict(ra=0, dec=0, radius_deg=0), dict(ra=float("nan"), dec=0, radius_deg=1)):
        with pytest.raises(InvalidDataError):
            tap.cone(**bad)
    with pytest.raises(InvalidDataError):
        tap.select("t", order_by="a; drop")


def test_tap_cache_retry_and_rejection(monkeypatch):
    monkeypatch.setattr(tap.time, "sleep", lambda s: None)
    c, f = client("gaia", ("SELECT", Table({"a": [1]})), fail=[ConnectionError("reset")])
    assert len(c.query("SELECT a FROM t")) == 1 and len(f.queries) == 2
    c.query("SELECT a FROM t")
    assert len(f.queries) == 2  # from the cache
    c.query("SELECT a FROM t", refresh=True)
    assert len(f.queries) == 3
    DALQueryError = type("DALQueryError", (Exception,), {})
    c, f = client("gaia", fail=[DALQueryError("no such column")] * 5)
    with pytest.raises(ArchiveError, match="no such column"):
        c.query("SELECT b FROM t")
    assert len(f.queries) == 1  # a rejected query is not repeated


def test_truncated_results_are_not_silent():
    c, f = client("gaia", ("SELECT", Table({"a": [1, 2]})), overflow=True)
    with pytest.raises(ArchiveError, match="cut the result off"):
        c.query("SELECT a FROM t")
    with pytest.raises(ArchiveError):  # the cached copy stays marked
        c.query("SELECT a FROM t")
    assert c.query("SELECT a FROM t", allow_truncated=True).meta["truncated"]


def test_object_columns_and_masks_survive_the_cache():
    t = Table({"s": np.array(["x", None, b"y"], object), "f": MaskedColumn([1.0, 2.0, 3.0], mask=[False, True, False])})
    c, _ = client("gaia", ("SELECT", t))
    a = c.query("SELECT s FROM t")
    b = c.query("SELECT s FROM t")
    assert list(a["s"]) == ["x", "", "y"] and b["f"].mask.tolist() == [False, True, False]


# ---- ASTRON VO and LOFAR Surveys

def test_lotss_catalogue_in_standard_units():
    c, f = client("astron_vo", (r"FROM lotss_dr3\.main_sources", lotss_table()))
    t = astron_vo.catalog("lotss_dr3", (180.0, 45.0), 0.1, tap=c)
    assert t["total_flux"].unit == "Jy" and t["total_flux"][0] == pytest.approx(0.010) and t["rms"][0] == pytest.approx(9e-5)
    assert t["freq"][0] == 144.0 and t.meta["collection"] == "lotss_dr3" and "CIRCLE" in f.queries[0]


def test_catalogue_without_units_or_columns_is_refused():
    t = lotss_table()
    t["total_flux"].unit = None
    with pytest.raises(ArchiveError, match="no unit for column total_flux"):
        astron_vo.to_standard(t, astron_vo.get("lotss_dr3"))
    t = lotss_table()
    t.remove_column("isl_rms")
    with pytest.raises(ArchiveError, match="rms"):
        astron_vo.to_standard(t, astron_vo.get("lotss_dr3"))
    with pytest.raises(ArchiveError, match="find_tables"):
        astron_vo.catalog("sauron", (0, 0), 1)


def test_cutout_urls_follow_the_documented_form():
    u = lofar_surveys.cutout_url((180.0, 45.0), 30, "lotss_dr3")
    assert u == "https://lofar-surveys.org/dr3-cutout.fits?pos=12%3A00%3A00.000%20%2B45%3A00%3A00.00&size=30"
    assert "/dr2-low-cutout.fits?" in lofar_surveys.cutout_url("12:00:00 +45:00:00", 5, "lotss_dr2", True)
    with pytest.raises(InvalidDataError, match="no cutout"):
        lofar_surveys.cutout_url((0, 0), 5, "deep_dr1")
    with pytest.raises(InvalidDataError, match="60 arcmin"):
        lofar_surveys.cutout_url((0, 0), 90)


def test_resolve_target_forms():
    for t in ((180.0, 45.0), "180.0 45.0", "12:00:00 +45:00:00", "12h00m00s +45d00m00s"):
        p = vo.resolve_target(t)
        assert p.ra.deg == pytest.approx(180) and p.dec.deg == pytest.approx(45)


def test_apertif_products_and_calibrators():
    cols = Table({"column_name": ["obsid", "centeralpha", "centerdelta"], "unit": ["", "", ""], "ucd": ["", "", ""], "datatype": ["", "", ""], "description": ["", "", ""]})
    c, f = client("astron_vo", ("tap_schema", cols), ("continuum_images", Table({"obsid": ["191010042"], "beam_number": [7], "accref": ["https://x"]})))
    apertif.products("continuum", target=(200.0, 40.0), beam=7, tap=c)
    assert "beam_number = 7" in f.queries[-1] and "centeralpha" in f.queries[-1]
    apertif.calibrators_for("191010042", 7, tap=c)
    assert "img.obsid = cal.used_for" in f.queries[-1]
    with pytest.raises(InvalidDataError, match="0 to 39"):
        apertif.products("continuum", beam=40, tap=c)
    with pytest.raises(InvalidDataError, match="whole table"):
        apertif.products("continuum", tap=c)


# ---- LTA

SURL = "srm://srm.grid.sara.nl:8443/pnfs/grid.sara.nl/data/lofar/ops/projects/lc4_034/337115/L337115_SAP000_SB042_uv.MS_ab12cd34.tar"


def test_surl_parsing(tmp_path):
    s = lta.parse_surl(SURL)
    assert (s.site, s.project, s.sas_id, s.subband) == ("SURF Amsterdam", "lc4_034", "337115", 42)
    assert lta.parse_surl("srm://lofar-srm.fz-juelich.de:8443/pnfs/fz-juelich.de/data/x.tar").site == "FZ Jülich"
    assert lta.parse_surl("srm://lta-head.lofar.psnc.pl:8443/lofar/x.tar").site == "PSNC Poznań"
    for bad in ("https://srm.grid.sara.nl/x", "srm://evil-sara.nl.example.org/x", "srm:///x"):
        with pytest.raises(InvalidDataError):
            lta.parse_surl(bad)
    (tmp_path / "s.txt").write_text(f"# comment\n{SURL}\n\n{SURL}\n")
    assert len(lta.read_surls(tmp_path / "s.txt")) == 1


class Http:
    def __init__(self, *replies):
        self.replies, self.calls = list(replies), []

    def request(self, method, url, **kw):
        self.calls.append((method, url, kw))
        code, body = self.replies.pop(0)
        return type("R", (), {"status_code": code, "content": b"x", "is_redirect": code in (301, 302), "text": str(body), "json": lambda self: body})()


def test_stageit_request_and_wait():
    h = Http((201, {"id": 77}), (200, {"status": "new"}), (200, {"status": "in_progress"}), (200, {"status": "partial success"}))
    s = lta.StageIT("secret", session=h)
    rid = s.stage([SURL])
    m, url, kw = h.calls[0]
    assert (m, url) == ("POST", "https://sdc.astron.nl/stageit/api/staging/requests/")
    assert kw["json"] == {"surls": [SURL], "request_type": "stage"} and kw["headers"]["Authorization"] == "token secret"
    seen = []
    assert s.wait(rid, on_update=seen.append, sleep=lambda x: None)["state"] == "partial success"
    assert seen == ["new", "in progress", "partial success"]


def test_stageit_failures(monkeypatch, tmp_path):
    with pytest.raises(AuthenticationRequired, match="user privileges"):
        lta.StageIT("bad", session=Http((401, ""))).stage([SURL])
    with pytest.raises(AuthenticationRequired):  # a redirect to a login page is not a success
        lta.StageIT("bad", session=Http((302, ""))).stage([SURL])
    with pytest.raises(ArchiveError, match="aborted"):
        lta.StageIT("t", session=Http((200, {"status": "aborted"}))).wait(1)
    with pytest.raises(ArchiveError, match="unknown state"):
        lta.StageIT("t", session=Http((200, {"status": "sleeping"}))).wait(1)
    monkeypatch.delenv("STAGEIT_API_TOKEN", raising=False)
    monkeypatch.setenv("HOME", str(tmp_path))
    with pytest.raises(AuthenticationRequired, match="profile"):
        lta.StageIT(session=Http())
    (tmp_path / ".stagingrc").write_text("api_token=abc\n")
    assert lta._token() == "abc"


def test_macaroon_and_webdav_lists(tmp_path):
    (tmp_path / "m.txt").write_text("MDAx\n")
    (tmp_path / "r.conf").write_text("[x]\ntype = webdav\nbearer_token = MDAy\n")
    assert lta.read_macaroon(tmp_path / "m.txt") == "MDAx" and lta.read_macaroon(tmp_path / "r.conf") == "MDAy"
    with pytest.raises(InvalidDataError, match="one site at a time"):
        lta.download_staged(["https://a.surfsara.nl/x.tar", "https://b.fz-juelich.de/y.tar"], tmp_path / "m.txt", tmp_path)
    with pytest.raises(InvalidDataError, match="logs"):
        lta.download_staged(["https://a.surfsara.nl/x.tar?authz=MDAx"], tmp_path / "m.txt", tmp_path)


# ---- downloads

class Web:
    """Serves bytes by URL and records the headers it was sent."""

    def __init__(self, files):
        self.files, self.seen = files, []

    def get(self, url, headers=None, **kw):
        self.seen.append((url, dict(headers or {})))
        body = self.files.get(url)
        code = 404 if body is None else 200

        class R:
            status_code = code
            headers: dict = {}

            def iter_content(self, chunk_size):
                yield body or b""

        return R()


def tar_bytes(names=("L1_SB000.MS/table.dat", "L1_SB000.MS/ANTENNA/table.dat")):
    b = io.BytesIO()
    with tarfile.open(fileobj=b, mode="w") as t:
        for n in names:
            i = tarfile.TarInfo(n)
            i.size = 4
            t.addfile(i, io.BytesIO(b"data"))
    return b.getvalue()


def test_staged_download_and_unpack(tmp_path):
    base = "https://webdav.grid.surfsara.nl:2882/pnfs/"
    web = Web({f"{base}{i}.tar": tar_bytes() for i in range(6)})
    (tmp_path / "webdav.txt").write_text("\n".join(web.files))
    (tmp_path / "macaroon.txt").write_text("MDAx")
    r = lta.download_staged(tmp_path / "webdav.txt", tmp_path / "macaroon.txt", tmp_path / "raw", session_factory=lambda: web).raise_on_failure()
    assert len(r.done) == 6 and all(h["Authorization"] == "Bearer MDAx" for _, h in web.seen)
    assert "MDAx" not in "".join(p.read_text() for p in (tmp_path / "raw").rglob("*.json"))
    assert retrieve.extract_tar(r.done[0].path, tmp_path / "ms") == [tmp_path / "ms" / "L1_SB000.MS"]


def test_bulk_download_reports_failures_and_continues(tmp_path):
    web = Web({"https://mast.stsci.edu/a.tar": tar_bytes()})
    r = retrieve.fetch_all(["https://mast.stsci.edu/a.tar", "https://mast.stsci.edu/b.tar", "https://example.org/c.tar"], tmp_path, archive="mast",
                           session_factory=lambda: web, retries=1)
    assert len(r.done) == 1 and len(r.failed) == 2
    assert not any("example.org" in u for u, _ in web.seen)  # hosts that are not registered are never contacted
    with pytest.raises(ArchiveError, match="2 of 3"):
        r.raise_on_failure()
    with pytest.raises(InvalidDataError, match="same file"):
        retrieve.fetch_all(["https://mast.stsci.edu/a/x.fits", "https://mast.stsci.edu/b/x.fits"], tmp_path, archive="mast")


def test_unsafe_tar_is_refused(tmp_path):
    (tmp_path / "x.tar").write_bytes(tar_bytes(("../evil",)))
    with pytest.raises(InvalidDataError, match="unsafe"):
        retrieve.extract_tar(tmp_path / "x.tar", tmp_path / "out")
    assert not (tmp_path / "evil").exists()
    (tmp_path / "y.tar").write_bytes(tar_bytes())
    with pytest.raises(InvalidDataError, match="more than the limit"):
        retrieve.extract_tar(tmp_path / "y.tar", tmp_path / "out", max_bytes=5)


# ---- other radio archives

def test_alma_uid_query_and_mous_summary():
    assert radio.alma_uid("uid___A001_X1296_X193") == "uid://A001/X1296/X193"
    for bad in ("A001/X1/X2", "uid://A001/X1", "uid://A001/X1/X2' OR '1'='1"):
        with pytest.raises(InvalidDataError):
            radio.alma_uid(bad)
    t = Table({"member_ous_uid": ["uid://A001/X1/X2"] * 3 + ["uid://A001/X1/X3"], "target_name": ["a", "a", "b", "a"], "band_list": ["6"] * 4, "asdm_uid": ["e1", "e2", "e2", "e3"],
               "spatial_resolution": [0.3, 0.2, 0.4, 1.0], "sensitivity_10kms": [1.0, 2.0, 3.0, 4.0]})
    c, f = client("alma", ("ivoa.obscore", t))
    r = radio.alma_mous(radio.alma_search(project="2019.1.00001.S", band=6, freq_ghz=230.538, tap=c))
    assert len(r) == 2 and r["n_eb"][0] == 2 and r["targets"][0] == "a,b" and r["resolution_arcsec"][0] == 0.2
    assert "data_rights = 'Public'" in f.queries[0] and "band_list LIKE '%6%'" in f.queries[0]
    with pytest.raises(InvalidDataError, match="target, a MOUS or a project"):
        radio.alma_search(tap=c)


def test_alma_files_are_classified():
    urls = ["https://x/2019_uid___A002_X1.asdm.sdm.tar", "https://x/member.uid.cube.pbcor.fits", "https://x/2019.1_auxiliary.tar", "https://x/readme.txt"]

    class Alma:
        def get_data_info(self, uid, expand_tarfiles):
            return Table({"access_url": urls, "content_length": [1, 2, 3, 4]})

    t = radio.alma_files("uid://A001/X1/X2", "all", Alma())
    assert list(t["file_class"]) == ["raw", "product", "auxiliary", "auxiliary"]
    assert len(radio.alma_files("uid://A001/X1/X2", "raw", Alma())) == 1


def test_casda_release_filter_and_login():
    t = Table({"obs_id": ["a", "b", "c"], "obs_release_date": ["2020-01-01T00:00:00", "2999-01-01T00:00:00", ""]})
    c, _ = client("casda", ("obscore", t))
    assert list(radio.casda_search((10, -30), tap=c)["obs_id"]) == ["a"]


def test_meerkat_links():
    with pytest.raises(AuthenticationRequired, match="no token"):
        radio.meerkat_open("https://archive-gw-1.kat.ac.za/1/1_sdp_l0.full.rdb")
    with pytest.raises(InvalidDataError):
        radio.meerkat_open("https://archive.example.org/1/1_sdp_l0.full.rdb?token=x")
    assert "tokenised link" in radio.portal("meerkat")


# ---- space and catalogues

def test_space_searches_build_the_right_queries():
    c, f = client("gaia", ("gaia_source", Table({"source_id": [1]})))
    assert space.gaia_search((10, 20), g_max=18, tap=c).meta["epoch"] == 2016.0
    assert "phot_g_mean_mag < 18.0" in f.queries[0]
    c, f = client("heasarc", ("chanmaster", Table({"obsid": [1]})))
    space.heasarc_search("chandra", (10, 20), tap=c)
    c, f = client("vizier", ("VIII/65/nvss", Table({"NVSS": ["x"]})))
    assert catalogs.survey("nvss", (10, 20), 0.1, tap=c).meta["catalogue"] == "NVSS"
    assert 'FROM "VIII/65/nvss"' in f.queries[0]
    with pytest.raises(InvalidDataError, match="Unknown survey"):
        catalogs.survey("nope", (0, 0), 1)
    with pytest.raises(InvalidDataError, match="Unknown mission"):
        space.mast_search((0, 0), missions=("HUBBLE2",))


# ---- unified search

def test_unified_search_keeps_failures_visible(monkeypatch):
    monkeypatch.setattr(tap.time, "sleep", lambda s: None)
    obs = Table({"obs_collection": ["ALMA"], "instrument_name": ["ALMA"], "obs_id": ["1"], "target_name": ["x"], "dataproduct_type": ["cube"], "s_ra": [10.0], "s_dec": [20.0],
                 "em_min": [0.0013], "em_max": [0.0014], "s_resolution": [0.5], "t_exptime": [60.0], "calib_level": [2], "access_url": ["https://a"], "data_rights": ["Public"]})
    good, _ = client("alma", ("obscore", obs))
    empty, _ = client("eso", ("obscore", obs[:0]))
    bad, _ = client("casda", fail=[ConnectionError("down")] * 3)
    t = unified.search((10, 20), archives=["alma", "eso", "casda"], clients={"alma": good, "eso": empty, "casda": bad})
    assert len(t) == 1 and t["freq_max_hz"][0] == pytest.approx(299792458 / 0.0013)
    assert t.meta["searched"] == {"alma": 1, "eso": 0} and "down" in t.meta["failed"]["casda"]
    with pytest.raises(InvalidDataError, match="No TAP service was found"):
        unified.search((10, 20), archives=["meerkat"])


def test_archive_check_needs_a_real_capabilities_document():
    def get(url, **kw):
        body = b"<capabilities/>" if "gaia" in url or "gea" in url else b"<html>login</html>"
        return type("R", (), {"status_code": 200, "iter_content": lambda self, n: iter([body])})()

    t = unified.check(["gaia", "alma", "gmrt"], get=get)
    assert list(t["ok"]) == [True, False, True]


# ---- live

@pytest.mark.live
def test_live_lotss_dr3_table_and_units():
    t = astron_vo.catalog("lotss_dr3", (180.0, 50.0), 0.2, tap=astron_vo.client(use_cache=False))
    assert len(t) > 10 and 0 < np.median(t["rms"]) < 1e-3


@pytest.mark.live
def test_live_cutout(tmp_path):
    from apdt.core.image import read_image

    im = read_image(lofar_surveys.cutout("12:00:00 +50:00:00", 3, tmp_path))
    assert im.beam.maj == pytest.approx(6, abs=0.5)


@pytest.mark.live
def test_live_services_answer():
    t = unified.check()
    assert all(t["ok"]), t[~t["ok"]]
