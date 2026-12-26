"""End-to-end on synthetic Roman-like catalogues, through real parquet files and the real cycle."""
import importlib.util
import io
import json
import re
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np
import pytest

pa = pytest.importorskip("pyarrow", reason="needs the transient-hunter extra")
pytest.importorskip("requests", reason="needs the transient-hunter extra")
import pyarrow.parquet as pq

from achird.transient_hunter import archive, catalog, cli, config, cycle, detect, images, known
from achird.transient_hunter.store import Store

RA0, DEC0 = 150.16, 2.117
T = {0: 61337.0, 1: 61356.0, 2: 61382.0}


def nJy(m):
    return 10 ** ((31.4 - m) / 2.5)


class FakeMast:
    def __init__(self, seed=0, inject=True, epochs=(0, 1, 2), filters=("F062", "F158"), new_names=False):
        r = np.random.default_rng(seed)
        n = 2500
        x, y = r.uniform(-230, 230, (2, n))
        m = 26.5 - r.exponential(1.3, n)
        ext = r.random(n) < .5
        self.files, self.rows = {}, []
        for fi, filt in enumerate(filters):
            for e in epochs:
                for d in range(4):
                    name = f"r{1049:05d}{e:014d}_{d:04d}_wfi10_{filt.lower()}"
                    X, Y, MG, EX = x.copy(), y.copy(), m.copy(), ext.copy()
                    if inject:
                        add = [(10, 10, {0: 23.23, 1: 24.46, 2: 25.05}[e]),       # fades like T1-02
                               (-60, 40, {0: None, 1: None, 2: 23.8}[e]),          # appears
                               (50, -70 + 0.5 * d, 23.0 if e == 1 else None),      # moves between dithers
                               (120, -30, 22.0 if e == 2 and d != 1 else None),    # the catalogue misses it, also while it is bright
                               (-120, 90, 21.5 if e == 1 else None)]               # a piece of a diffraction spike
                        if d == 1 and e == 2:
                            add.append((90, 90, 22.0))                            # single-exposure cosmic ray
                        for q in add:
                            if q[2]:
                                X, Y, MG, EX = np.r_[X, q[0]], np.r_[Y, q[1]], np.r_[MG, q[2]], np.r_[EX, False]
                    ox, oy = r.uniform(-15, 15, 2)
                    k = (np.abs(X - ox) < 220) & (np.abs(Y - oy) < 220)
                    sx, sy = r.normal(0, .15, 2)                 # pointing error
                    zp = 1 + r.normal(0, .08)                    # calibration drift
                    f, er = nJy(MG[k]), np.full(k.sum(), 8.0)
                    er = np.hypot(er, .004 * f)
                    fo = r.normal(f, er)
                    s = fo > 5 * er
                    width = np.where(np.hypot(X[k] + 120, Y[k] - 90) < .3, 1.8, .3).astype("f4")
                    ra, dec = catalog.unproject((X[k] + sx + r.normal(0, .01, k.sum()))[s], (Y[k] + sy + r.normal(0, .01, k.sum()))[s], RA0, DEC0)
                    b = filt.lower()
                    col = (lambda a: f"psf_{b}_{a}") if fi == 0 else (lambda a: f"psf_{a}")   # both schema styles
                    t_ = pa.table({"label": np.arange(s.sum()), "ra": ra, "dec": dec, col("flux"): (fo[s] * zp).astype("f4"),
                                   col("flux_err"): (er[s] * zp).astype("f4"), "is_extended": EX[k][s], "fwhm": width[s],
                                   "warning_flags": np.zeros(s.sum(), "i4"), "image_flags": np.zeros(s.sum(), "i4")})
                    buf = io.BytesIO(); pq.write_table(t_, buf)
                    self.files[name] = buf.getvalue()
                    self.rows.append(dict(name=name, program=1049, detector="WFI10", filter=filt, mjd=T[e] + .03 * d))
        self.down = False

    def exposures(self, programs):
        if self.down:
            raise TimeoutError("MAST down")
        return self.rows

    def fetch(self, name, path):
        path.write_bytes(self.files[name]); return True

    def image(self, name):
        raise ImportError("the packages for images are not installed")


@pytest.fixture
def env(tmp_path, monkeypatch):
    sent = []
    monkeypatch.setattr(cycle, "push", lambda c, t, b: sent.append((t, b)) or True)
    monkeypatch.setattr(known, "stars", lambda ra, dec: ({"SIMBAD": "none", "Gaia DR3": "none"}, False))
    monkeypatch.setattr(known, "tns_refresh", lambda *a: None)
    config.init(tmp_path)
    return Store(tmp_path), config.load(tmp_path), sent


def found(store):
    out = []
    for r in store.q("SELECT * FROM cands"):
        x, y = catalog.project(r["ra"], r["dec"], RA0, DEC0)
        out.append((float(x), float(y), r, json.loads(r["data"])))
    return out


def test_recovers_injections_and_rejects_junk(env):
    s, cfg, sent = env
    cycle.run(s, cfg, FakeMast())
    F = found(s)
    at = lambda x, y, r=1: [q for q in F if np.hypot(q[0] - x, q[1] - y) < r]
    fader, new = at(10, 10), at(-60, 40)
    assert len(fader) == len(new) == 1
    assert set(fader[0][3]["bands"]) == {"F062", "F158"}
    b = fader[0][3]["bands"]["F062"]
    assert b["kind"] == "faded" and abs(b["delta_mag"] - 1.82) < .15
    assert new[0][3]["bands"]["F062"]["kind"] == "appeared"
    assert not at(50, -69, 3) and not at(90, 90)
    assert len(F) == 2
    assert len(sent) == 1 and "TNS was NOT checked" in sent[0][1]
    assert "150." not in sent[0][1]                         # no coordinates leave the machine
    txt = (s.home / "drafts" / f'TH-{new[0][2]["id"]:04d}.txt').read_text("utf-8")
    assert "Last non-det. 20" in txt and "submit it yourself" in txt
    cycle.run(s, cfg, FakeMast())
    assert len(sent) == 1                                   # no repeat alert


def test_candidates_go_to_the_shared_database(env, tmp_path, monkeypatch):
    from achird.candidates import CandidateStore
    store, cfg, _ = env
    monkeypatch.setenv("ACHIRD_DB", str(tmp_path / "shared" / "all.db"))
    cycle.run(store, cfg, FakeMast())
    db = CandidateStore(tmp_path / "shared" / "all.db")
    rows = db.list()
    alerted = store.q("SELECT * FROM cands WHERE status='new' AND score>=?", cfg["alert"]["min_score"])
    assert len(rows) == len(alerted) == 2 and set(rows["status"]) == {"DETECTED"} and set(rows["data_kind"]) == {"UNVERIFIED"}
    assert rows["selection_reason"].str.contains("Achird Transient Hunter score").all() and set(rows["observatory"]) == {"Nancy Grace Roman Space Telescope"}
    before = [db.get(c) for c in rows["candidate_id"]]
    assert {e["kind"] for c in before for e in c["evidence"]} == {"other"}      # TNS was not checked, so this is no cross-match
    cycle.share(store, cfg)
    assert [db.get(c) for c in rows["candidate_id"]] == before                  # nothing new, nothing added
    store.x("UPDATE cands SET status='known' WHERE id=?", alerted[0]["id"])     # the TNS lists it now
    cycle.share(store, cfg)
    assert len(db.list()) == 2 and sorted(len(db.get(c)["detections"]) for c in rows["candidate_id"]) == [1, 2]


def picture(flux, spike=0.0, seed=0):
    """A Roman-like image with a source, or a diffraction spike, at the position that is asked for."""
    y, x = np.mgrid[:101, :101] - 50
    njy = np.random.default_rng(seed).normal(300, 15, x.shape) + flux / (2 * np.pi) * np.exp(-(x ** 2 + y ** 2) / 2)
    njy += spike * np.exp(-(x * .5 - y * .866) ** 2 / 2)
    dq = np.zeros(x.shape, "u4")
    dq[50, 55], njy[50, 55] = 1, 1e6                        # a pixel that must be ignored
    wcs = type("Wcs", (), {"invert": lambda self, ra, dec: (50.2, 49.9)})()
    return type("Image", (), {"tree": {"roman": {"data": njy / 150, "dq": dq, "meta": {
        "wcs": wcs, "photometry": {"conversion_megajanskys": .5, "pixel_area": 3e-13}}}}})()


@pytest.mark.parametrize("bright, faint, artefact, delta, note", [
    ((5000,), (0,), False, None, "visible on one date only"),
    ((5000,), (1500,), False, 1.31, "changed by"),
    ((5000,), (4900,), True, 0.02, "no change"),
    ((0, 800), (0,), True, None, "a line"),
    ((200,), (0,), False, None, "not checked (too faint"),
])
def test_what_the_images_say(bright, faint, artefact, delta, note):
    a, b = (images.stamp(picture(*p, seed=i), 1.0, 2.0) for i, p in enumerate((bright, faint)))
    assert a.shape == (61, 61) and np.isnan(a[30, 35]) and np.isnan(a).sum() == 1
    r = images.compare(a, b, 0.3)
    assert r["artefact"] is artefact and r["note"].startswith(note)
    assert r["delta_mag"] == (None if delta is None else pytest.approx(delta, abs=.12))
    if bright[0] == 5000:
        assert images.measure(a)[0] == pytest.approx(5000 * .96, rel=.05)       # the aperture holds 96% of this source


@pytest.mark.parametrize("bright, faint, status, alerts", [
    ((5000,), (0,), "new", 1), ((5000,), (4900,), "artefact", 0), ((0, 800), (0,), "artefact", 0)])
def test_the_images_decide_what_is_reported(env, bright, faint, status, alerts):
    from achird.candidates import CandidateStore, shared_db
    store, cfg, sent = env
    cfg["alert"]["cutouts_per_cycle"] = 1

    class Mast(FakeMast):
        calls = 0

        def image(self, name):
            Mast.calls += 1
            return picture(*(bright if Mast.calls % 2 else faint))

    cycle.run(store, cfg, Mast())
    waiting = [r for r in store.q("SELECT * FROM cands") if json.loads(r["data"])["checks"].get("Images") == cycle.WAITING]
    assert Mast.calls == 2 and len(waiting) == 1                                # one candidate per cycle, the other one is not reported yet
    assert len(CandidateStore(shared_db()).list()) == alerts
    for _ in range(3):
        cycle.run(store, cfg, Mast())
    assert Mast.calls == 4                                                      # nothing is downloaded twice
    assert {r["status"] for r in store.q("SELECT status FROM cands")} == {status}
    db = CandidateStore(shared_db())
    assert len(db.list()) == len(sent) == 2 * alerts
    assert "_images" not in (store.home / "dashboard.html").read_text("utf-8")
    if alerts:
        assert "Images: visible on one date only" in str([db.get(c)["evidence"] for c in db.list()["candidate_id"]])


def test_images_that_cannot_be_read_are_tried_again(env):
    store, cfg, sent = env

    class Mast(FakeMast):
        def image(self, name):
            raise OSError("the archive answers 500")

    for alerts in (0, 0, 1):
        cycle.run(store, cfg, Mast())
        assert len(sent) == alerts
    assert "not checked (OSError)" in (store.home / "dashboard.html").read_text("utf-8")


def test_a_known_star_stays_known(env, monkeypatch):
    store, cfg, sent = env
    monkeypatch.setattr(known, "stars", lambda ra, dec: ({"SIMBAD": "a star", "Gaia DR3": "1, G=20"}, True))
    cycle.run(store, cfg, FakeMast())
    store.x("UPDATE cats SET analysed=0")
    cycle.run(store, cfg, FakeMast())
    assert {r["status"] for r in store.q("SELECT status FROM cands")} == {"star"} and not sent


def test_the_dates_that_are_compared():
    p = lambda t, mag, limit=25.0: dict(name=f"{t}", mjd=t, mag=mag, limit=limit)
    lc = [p(10.0, None, 25.1), p(10.1, None, 25.2), p(20.0, 21.0), p(20.1, None, 26.0), p(20.2, 20.9)]
    assert [q["name"] for q in images.pick({"lc": lc})] == ["20.2", "10.1"]     # not 20.1: that is the date on which it is bright
    assert [q["name"] for q in images.pick({"lc": [p(1.0, 20.0), p(9.0, 22.0)]})] == ["1.0", "9.0"]


def test_flags_that_do_not_fit():
    c = dict(delta_mag=1.0, sigma=10.0, kind="faded", host_arcsec=None, flags=[])
    ext, slow = "measured as extended: galaxy nucleus or bad deblend possible", "short time span in the bright epoch: a slow Solar System object is possible"
    assert detect.score(c) == detect.score({**c, "flags": [ext]}) == pytest.approx(detect.score({**c, "flags": [slow]}) + 1.2)


def test_a_flood_of_candidates_stays_out_of_the_shared_database(env, monkeypatch, caplog):
    from achird.candidates import CandidateStore, shared_db
    store, cfg, _ = env
    monkeypatch.setattr(cycle, "TOO_MANY", 1)
    cycle.run(store, cfg, FakeMast())
    assert CandidateStore(shared_db()).list().empty and "Raise alert.min_score" in caplog.text
    cfg["alert"]["min_score"] = sorted(r["score"] for r in store.q("SELECT score FROM cands"))[-1]
    cycle.share(store, cfg)
    assert len(CandidateStore(shared_db()).list()) == 1


def test_a_broken_shared_database_does_not_stop_the_search(env, tmp_path):
    store, cfg, _ = env
    (tmp_path / "bad.db").write_text("not a database, but long enough to be mistaken for one" * 20)
    cfg["candidates"]["db"] = str(tmp_path / "bad.db")
    assert cycle.run(store, cfg, FakeMast()) and store.get("last_error") is None


@pytest.mark.parametrize("seed", range(1, 9))
def test_empty_sky_is_quiet(env, seed):
    s, cfg, sent = env
    cycle.run(s, cfg, FakeMast(seed, inject=False))
    assert found(s) == [] and sent == []


def test_incremental_arrival(env):
    s, cfg, sent = env
    cycle.run(s, cfg, FakeMast(3, epochs=(0,)))
    assert not found(s)
    cycle.run(s, cfg, FakeMast(3, epochs=(0, 1, 2)))
    assert len(found(s)) == 2


def test_tns_known_is_not_alerted(env):
    s, cfg, sent = env
    ra, dec = catalog.unproject(10, 10, RA0, DEC0)
    ra2, dec2 = catalog.unproject(-60, 40, RA0, DEC0)
    z = io.BytesIO()
    with zipfile.ZipFile(z, "w") as f:
        f.writestr("a.csv", '"2026-12-22 00:00:00 - 23:59:59"\n"objid","name_prefix","name","ra","declination"\n'
                   f'"1","AT","2026anlz","{ra}","{dec}"\n"2","SN","2026zz","{ra2}","{dec2}"\n')
    known.save_tns(z.getvalue(), s.home / "tns.npz")
    cycle.run(s, cfg, FakeMast())
    assert {r["status"] for r in s.q("SELECT status FROM cands")} == {"known"} and not sent


def test_outage_is_announced(env):
    s, cfg, sent = env
    m = FakeMast(); m.down = True
    for _ in range(4):
        with pytest.raises(TimeoutError):
            cycle.run(s, cfg, m)
    assert len(sent) == 1 and "down" in sent[0][0]
    assert "Last cycle failed" in (s.home / "dashboard.html").read_text("utf-8")


def test_rows_and_times():
    r = dict(fileSetName="r0104901001001001001_0001_wfi10_f062", program=1049, detector="WFI10",
             exposure_type="WFI_IMAGE", exposure_start_time="2026-10-24T09:29:58.1100000")
    p = archive.parse_row(r)
    assert p["filter"] == "F062" and abs(p["mjd"] - 61337.3958) < 1e-3
    assert archive.to_mjd("61337.5") == 61337.5
    assert archive.parse_row({**r, "exposure_type": "WFI_DARK"}) is None


def test_projection_roundtrip():
    x, y = np.array([-200., 3, 150]), np.array([90., -7, -220])
    for d in (-80, 0, 66):
        assert np.allclose(catalog.project(*catalog.unproject(x, y, 359.99, d), 359.99, d), (x, y), atol=1e-6)


def test_never_submits_to_tns():
    """The only TNS addresses are the public catalogue download and the search page a person opens."""
    src = "\n".join(p.read_text("utf-8") for p in sorted(Path(cycle.__file__).parent.glob("*.py")))
    assert set(re.findall(r"https?://[^\s\"']*wis-tns[^\s\"']*", src)) == {
        known.TNS_URL, "https://www.wis-tns.org/search?"}
    assert re.findall(r"requests\.\w+\([^,]*", src) == [
        """requests.post(f'{a["ntfy_server"].rstrip("/")}/{a["ntfy_topic"]}'""", "requests.post(TNS_URL"]


def test_missing_extra_is_explained(monkeypatch, tmp_path, capsys):
    real = importlib.util.find_spec
    monkeypatch.setattr(importlib.util, "find_spec", lambda n, *a: None if n == "pyarrow" else real(n, *a))
    home = tmp_path / "home"
    assert cli.main(["--home", str(home), "run"]) == 2
    assert "achird[transient-hunter]" in capsys.readouterr().err and not home.exists()


def test_core_cli_does_not_load_the_component():
    code = "import sys, achird.cli; sys.exit(any(m.startswith(('achird.transient_hunter', 'pyarrow')) for m in sys.modules))"
    assert subprocess.run([sys.executable, "-c", code]).returncode == 0
