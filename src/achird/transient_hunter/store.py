import json, sqlite3, time
from pathlib import Path

SCHEMA = '''
CREATE TABLE IF NOT EXISTS cats(name TEXT PRIMARY KEY, program INT, detector TEXT, filter TEXT,
  mjd REAL, state TEXT, tries INT DEFAULT 0, n INT, ra REAL, dec REAL, radius REAL, analysed INT DEFAULT 0);
CREATE TABLE IF NOT EXISTS cands(id INTEGER PRIMARY KEY, ra REAL, dec REAL, created REAL, updated REAL,
  score REAL, status TEXT, pushed INT DEFAULT 0, cutout TEXT, data TEXT);
CREATE TABLE IF NOT EXISTS kv(k TEXT PRIMARY KEY, v TEXT);
'''


class Store:
    def __init__(self, home):
        self.home = Path(home)
        (self.home / "catalogs").mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(self.home / "hunter.db")
        self.db.row_factory = sqlite3.Row
        self.db.executescript(SCHEMA)

    def q(self, sql, *a):
        return self.db.execute(sql, a).fetchall()

    def x(self, sql, *a):
        cur = self.db.execute(sql, a)
        self.db.commit()
        return cur

    def get(self, k, default=None):
        r = self.q("SELECT v FROM kv WHERE k=?", k)
        return json.loads(r[0]["v"]) if r else default

    def set(self, k, v):
        self.x("INSERT OR REPLACE INTO kv VALUES(?,?)", k, json.dumps(v))

    def upsert(self, cand, status):
        """Merge with an existing candidate within 0.5 arcsec (other filters land on the same row)."""
        import math
        d = 0.5 / 3600
        cosd = max(math.cos(math.radians(cand["dec"])), 1e-6)
        hit = None
        for r in self.q("SELECT * FROM cands WHERE dec BETWEEN ? AND ?", cand["dec"] - d, cand["dec"] + d):
            dra = (r["ra"] - cand["ra"] + 180) % 360 - 180
            if math.hypot(dra * cosd, r["dec"] - cand["dec"]) <= d:
                hit = r
        now = time.time()
        if hit is None:
            data = {"bands": {cand["filter"]: cand}}
            cur = self.x("INSERT INTO cands(ra,dec,created,updated,score,status,data) VALUES(?,?,?,?,?,?,?)",
                         cand["ra"], cand["dec"], now, now, cand["score"], status, json.dumps(data))
            return cur.lastrowid
        data = json.loads(hit["data"])
        data["bands"][cand["filter"]] = cand
        self.x("UPDATE cands SET updated=?, data=? WHERE id=?", now, json.dumps(data), hit["id"])
        return hit["id"]
