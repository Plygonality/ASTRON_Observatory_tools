import json, logging, time
from pathlib import Path
import numpy as np
import requests
from . import catalog, detect, images, known, report

log = logging.getLogger("hunter")
WAITING = "waiting for a later cycle"


def push(cfg, title, body):
    a = cfg["alert"]
    if not a["ntfy_topic"]:
        return False
    try:
        r = requests.post(f'{a["ntfy_server"].rstrip("/")}/{a["ntfy_topic"]}', data=body.encode(), headers={"Title": title}, timeout=30)
        r.raise_for_status()
        return True
    except Exception as e:
        log.warning("notification failed: %s", e)
        return False


def sync(store, mast, cfg):
    S = cfg["search"]
    for r in mast.exposures(S["programs"]):
        if not S["filters"] or r["filter"] in [f.upper() for f in S["filters"]]:
            store.db.execute("INSERT OR IGNORE INTO cats(name,program,detector,filter,mjd,state) VALUES(?,?,?,?,?,'queued')",
                             (r["name"], r["program"], r["detector"], r["filter"], r["mjd"]))
    store.db.commit()
    newest = store.q("SELECT max(mjd) m FROM cats")[0]["m"]
    if newest is None:
        return 0
    rows = store.q("SELECT * FROM cats WHERE state='queued' AND mjd>=? ORDER BY mjd DESC", newest - 3)
    if S["backfill"]:
        rows += store.q("SELECT * FROM cats WHERE state='queued' AND mjd<? ORDER BY tries, mjd DESC", newest - 3)
    n = fails = 0
    for r in rows[:S["max_catalogs_per_cycle"]]:
        raw, out = store.home / "catalogs" / "download.parquet", store.home / "catalogs" / f'{r["name"]}.npz'
        raw.unlink(missing_ok=True)
        try:
            if not mast.fetch(r["name"], raw):
                raise FileNotFoundError("no catalogue product")
            cnt, ra, dec, rad = catalog.slim(raw, out)
            store.x("UPDATE cats SET state='done', n=?, ra=?, dec=?, radius=? WHERE name=?", cnt, ra, dec, rad, r["name"])
            n, fails = n + 1, 0
        except Exception as e:
            fails += 1
            log.warning("%s: %s", r["name"], e)
            store.x("UPDATE cats SET tries=tries+1, state=CASE WHEN tries>=9 THEN 'missing' ELSE 'queued' END WHERE name=?", r["name"])
            if fails >= 10:
                raise RuntimeError(f"10 catalogue downloads failed in a row, last: {e}")
        finally:
            raw.unlink(missing_ok=True)
    return n


def analyse(store, cfg):
    cache = {}

    def load(name):
        if name not in cache:
            if len(cache) > 60:
                cache.pop(next(iter(cache)))
            with np.load(store.home / "catalogs" / f"{name}.npz") as z:
                cache[name] = {k: z[k] for k in z.files}
        return cache[name]

    touched = set()
    done = store.q("SELECT * FROM cats WHERE state='done' AND n>=20")
    for a in sorted((r for r in done if not r["analysed"]), key=lambda r: (r["filter"], r["ra"], r["mjd"])):
        near = [r for r in done if r["filter"] == a["filter"] and r["name"] != a["name"] and
                np.hypot(((r["ra"] - a["ra"] + 180) % 360 - 180) * np.cos(np.radians(a["dec"])), r["dec"] - a["dec"]) < r["radius"] + a["radius"]]
        # many exposures: keep the closest pointings per epoch so memory stays bounded
        near.sort(key=lambda r: (round(r["mjd"] / cfg["detect"]["epoch_gap_days"]), np.hypot(r["ra"] - a["ra"], r["dec"] - a["dec"])))
        per, keep = {}, []
        for r in near:
            k = round(r["mjd"] / cfg["detect"]["epoch_gap_days"])
            per[k] = per.get(k, 0) + 1
            if per[k] <= 8:
                keep.append(dict(r))
        cands, tested = detect.field(dict(a), keep[-80:], a["ra"], a["dec"], load, cfg["detect"])
        if tested and len(cands) > max(10, 0.02 * tested):
            log.warning("%s: %d of %d sources changed, so the exposure is suspect. Field skipped", a["name"], len(cands), tested)
            cands = []
        for c in cands:
            c["score"] = detect.score(c)
            touched.add(store.upsert(c, "new"))
        store.x("UPDATE cats SET analysed=1 WHERE name=?", a["name"])
    return touched


def vet(store, cfg, mast, touched):
    home, A = store.home, cfg["alert"]
    pending = {r["id"] for r in store.q("SELECT id FROM cands WHERE status='new' AND pushed=0")}
    cut = 0
    fresh = []
    for r in sorted((store.q("SELECT * FROM cands WHERE id=?", i)[0] for i in touched | pending), key=lambda r: -r["score"]):
        D = json.loads(r["data"])
        s = max(detect.score(b, len(D["bands"])) for b in D["bands"].values())
        ck = dict(D.get("checks", {}))
        ck["TNS"], name = known.tns_match(home, r["ra"], r["dec"])
        star = ck.get("_star", False)
        if s >= A["min_score"] and (not ck.get("Gaia DR3") or any("not checked" in str(v) for k, v in ck.items() if k != "TNS")):
            notes, star = known.stars(r["ra"], r["dec"])
            ck.update(notes, _star=star)
        status = "known" if name else "star" if star else "new"
        D["checks"] = ck
        best = max(D["bands"].values(), key=lambda b: b["score"])
        if s >= A["min_score"] and status == "new":
            pair = [p["name"] for p in images.pick(best, cfg["detect"]["epoch_gap_days"])]
            if ck.get("_images") == pair:
                pass                                        # looked at already
            elif not A["cutouts_per_cycle"]:
                ck["Images"] = "not checked (switched off in config.toml)"
            elif cut >= A["cutouts_per_cycle"]:
                ck["Images"] = WAITING
            else:
                cut += 1
                try:
                    (home / "cutouts").mkdir(exist_ok=True)
                    f = f'TH-{r["id"]:04d}.png'
                    seen = images.make(mast, best, home / "cutouts" / f, cfg["detect"])
                    store.x("UPDATE cands SET cutout=? WHERE id=?", f, r["id"])
                    ck.update({"Images": seen["note"], "_images": pair, "_artefact": seen["artefact"], "_delta": seen["delta_mag"]})
                except Exception as e:
                    log.warning("images of TH-%04d failed: %s", r["id"], e)
                    ck["_tries"] = ck.get("_tries", 0) + 1
                    retry = ck["_tries"] < 3 and not isinstance(e, ImportError)     # the archive may be back next time, a missing package is not
                    ck["Images"] = WAITING if retry else f"not checked ({type(e).__name__})"
            if ck.get("_images") == pair:
                if ck["_artefact"]:
                    status = "artefact"
                elif ck["_delta"] is not None and best["lower_limit"]:      # the images show it on both dates, so the limit is not the change
                    best.update(delta_mag=round(ck["_delta"], 3), lower_limit=False, kind={"appeared": "brightened", "vanished": "faded"}[best["kind"]])
                    best["score"] = detect.score(best)
                    s = max(detect.score(b, len(D["bands"])) for b in D["bands"].values())
        store.x("UPDATE cands SET score=?, status=?, data=? WHERE id=?", s, status, json.dumps(D), r["id"])
        if status == "new" and not r["pushed"] and s >= A["min_score"] and ck.get("Images") != WAITING:
            fresh.append((r["id"], s, ck["TNS"]))
    if fresh:
        top = fresh[0]
        body = f'Best: TH-{top[0]:04d}, score {top[1]:.1f}. ' + ("TNS was NOT checked. " if "not checked" in top[2] else "") + "Open the dashboard."
        if push(cfg, f"{len(fresh)} new transient candidate(s)", body):
            for i, *_ in fresh:
                store.x("UPDATE cands SET pushed=1 WHERE id=?", i)
    return fresh


TOO_MANY = 200


def share(store, cfg):
    """Copy the candidates to the database that all ACHIRD tools share. One that turns out to be known gets that as evidence."""
    from achird.candidates import CandidateStore, Find, shared_db
    db = CandidateStore(Path(cfg["candidates"]["db"] or shared_db()).expanduser())
    there = set(db.list()["candidate_id"])
    finds = []
    for r in store.q("SELECT * FROM cands"):
        D = json.loads(r["data"])
        b = max(D["bands"].values(), key=lambda b: b["score"])
        checks = {k: v for k, v in D.get("checks", {}).items() if k in ("TNS", "SIMBAD", "Gaia DR3", "Images")}
        known_at = [v for k, v in checks.items() if k != "Images"]
        full = len(known_at) == 3 and not any("not checked" in str(v) for v in known_at)
        f = Find(
            key=f'hunter:{r["ra"]:.5f}:{r["dec"]:.5f}', source_sha256="NO-CHECKSUM", source_file=b["lc"][-1]["name"],
            data_kind="UNVERIFIED",             # the catalogues come from MAST, but no checksum of them is kept
            reason=f'Source {b["kind"]}: {"at least " if b["lower_limit"] else ""}{b["delta_mag"]:.2f} mag in {b["filter"]}, {b["sigma"]:.1f} sigma. Achird Transient Hunter score {r["score"]:.1f}',
            ra=r["ra"], dec=r["dec"], snr=b["sigma"], observatory="Nancy Grace Roman Space Telescope", instrument="WFI", filter=", ".join(sorted(D["bands"])),
            flags="; ".join(b["flags"]), row={"hunter_id": f'TH-{r["id"]:04d}', "hunter_status": r["status"], "score": r["score"], "bands": D["bands"]},
            evidence=[("crossmatch" if full else "other", "; ".join(f"{k}: {v}" for k, v in checks.items()), checks)] if checks else [])
        if f.candidate_id in there or r["status"] == "new" and r["score"] >= cfg["alert"]["min_score"] and checks.get("Images") != WAITING:
            finds.append((f, f'hunter:{r["status"]}:{r["updated"]}'))
    new = sum(f.candidate_id not in there for f, _ in finds)
    if new > TOO_MANY:                          # nothing can be deleted there
        log.warning("%d new candidates at once point to bad data, so they are only on the dashboard. "
                    "Raise alert.min_score to put the best of them in the shared list", new)
        finds = [(f, run) for f, run in finds if f.candidate_id in there]
    for f, run in finds:
        db.add([f], "Achird Transient Hunter", run)


def run(store, cfg, mast):
    try:
        known.tns_refresh(store.home, cfg["tns"])
        n = sync(store, mast, cfg)
        fresh = vet(store, cfg, mast, analyse(store, cfg))
        try:
            share(store, cfg)
        except Exception:                       # the candidates are still on the dashboard, and the next cycle tries again
            log.exception("the candidates could not be copied to the shared database")
        store.set("last_ok", time.time())
        store.set("last_error", None)
        store.set("fails", 0)
        log.info("cycle done: %d catalogues read, %d candidates to look at", n, len(fresh))
        return fresh
    except Exception as e:
        k = store.get("fails", 0) + 1
        store.set("fails", k)
        store.set("last_error", f"{type(e).__name__}: {e}")
        if k == 3:                              # silence must never look like an empty sky
            push(cfg, "Transient Hunter is down", "Three cycles in a row failed. Check hunter.log.")
        raise
    finally:
        report.build(store, cfg, store.home)
