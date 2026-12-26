import argparse, importlib.util, logging, logging.handlers, os, sys, time, webbrowser
from pathlib import Path
from . import config
from .store import Store

log = logging.getLogger("hunter")


def missing_dependency():
    """Message naming the extra to install, or None. The command exists even without the extra."""
    from achird.core.errors import OptionalDependencyError
    for m in ("astroquery", "pyarrow", "requests"):
        if importlib.util.find_spec(m) is None:
            return str(OptionalDependencyError(m, "transient-hunter", "Transient Hunter"))


def lock(home):
    f = home / "hunter.lock"
    if f.exists() and time.time() - f.stat().st_mtime > 6 * 3600:
        f.unlink()                              # left behind by a crash or power cut
    try:
        os.close(os.open(f, os.O_CREAT | os.O_EXCL))
        return f
    except FileExistsError:
        return None


def main(argv=None, prog="hunter"):
    p = argparse.ArgumentParser(prog=prog, description="Achird Transient Hunter: watch Roman's public source catalogues for anything that appears, vanishes or changes.")
    p.add_argument("--home", default=os.environ.get("HUNTER_HOME", str(Path.home() / "transient-hunter-data")))
    p.add_argument("cmd", choices=["init", "doctor", "run", "open", "test-push"])
    a = p.parse_args(argv)
    if a.cmd in ("doctor", "run", "test-push"):
        problem = missing_dependency()
        if problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 2
    home = Path(a.home)
    f = config.init(home)
    cfg = config.load(home)
    h = [logging.handlers.RotatingFileHandler(home / "hunter.log", maxBytes=2_000_000, backupCount=2, encoding="utf-8")]
    if sys.stderr:                              # pythonw has none
        h.append(logging.StreamHandler())
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", handlers=h)
    if a.cmd == "init":
        print(f"Settings: {f}\nPhone alerts: subscribe to this topic in the ntfy app: {cfg['alert']['ntfy_topic']}")
    elif a.cmd == "open":
        webbrowser.open((home / "dashboard.html").as_uri())
    elif a.cmd == "test-push":
        from .cycle import push
        print("sent" if push(cfg, "Transient Hunter", "Test alert. Notifications work.") else "failed, see hunter.log")
    elif a.cmd == "doctor":
        return doctor(home, cfg)
    else:
        L = lock(home)
        if not L:
            log.info("another cycle is still running")
            return 0
        try:
            from . import archive, cycle
            cycle.run(Store(home), cfg, archive.Mast())
        except Exception:
            log.exception("cycle failed")
            return 1
        finally:
            L.unlink(missing_ok=True)
    return 0


def doctor(home, cfg):
    """Check each live service once, with real requests."""
    from . import archive, catalog, known
    bad = 0

    def step(name, fn):
        nonlocal bad
        try:
            print(f"OK    {name}: {fn()}")
        except Exception as e:
            bad += 1
            print(f"FAIL  {name}: {type(e).__name__}: {e}")
    rows = []

    def search():
        rows.extend(archive.Mast().exposures((cfg["search"]["programs"] or [1049])[:1]))
        if not rows:
            raise RuntimeError("no imaging exposures found")
        return f"{len(rows)} detector exposures"

    def cat():
        m, tmp = archive.Mast(), home / "doctor.parquet"
        try:
            for r in rows[:5]:
                if m.fetch(r["name"], tmp):
                    return f"{catalog.slim(tmp, home / 'doctor.npz')[0]} sources in {r['name']}"
            raise RuntimeError("none of 5 exposures has a source catalogue")
        finally:
            tmp.unlink(missing_ok=True)
            (home / "doctor.npz").unlink(missing_ok=True)

    def tns():
        if not cfg["tns"]["user_id"]:
            raise RuntimeError("set tns.user_id and tns.user_name in config.toml")
        known.tns_refresh(home, cfg["tns"])
        s = known.tns_match(home, 150.162047, 2.117035)[0]
        if "2026anlz" not in s:
            raise RuntimeError(f"expected AT 2026anlz at the T1-02 position, got: {s}")
        return s
    step("MAST search", search)
    step("MAST catalogue", cat)
    step("TNS, tested on T1-02", tns)

    def star():
        n = known.stars(150.162047, 2.117035)[0]
        if any("not checked" in v for v in n.values()):
            raise RuntimeError(str(n))
        return n
    step("SIMBAD and Gaia", star)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
