"""Known-object checks. A check that could not run is reported as 'not checked', never as clean."""
import csv, io, json, logging, time, zipfile
import numpy as np
import requests

log = logging.getLogger("hunter")
TNS_URL = "https://www.wis-tns.org/system/files/tns_public_objects/tns_public_objects.csv.zip"


def tns_refresh(home, cfg):
    """Daily public TNS catalogue. Needs only the user ID and name, no API key."""
    f = home / "tns.npz"
    if f.exists() and time.time() - f.stat().st_mtime < 6 * 3600:
        return
    if not cfg["user_id"] or not cfg["user_name"]:
        return
    ua = "tns_marker" + json.dumps({"tns_id": cfg["user_id"], "type": "user", "name": cfg["user_name"]})
    try:
        r = requests.post(TNS_URL, headers={"User-Agent": ua}, timeout=180)
        r.raise_for_status()
        save_tns(r.content, f)
    except Exception as e:
        log.warning("TNS catalogue not refreshed: %s", e)


def save_tns(blob, f):
    z = zipfile.ZipFile(io.BytesIO(blob))
    lines = z.read(z.namelist()[0]).decode("utf-8", "replace").splitlines()
    start = next(i for i, l in enumerate(lines[:5]) if "declination" in l)   # line 1 is a date range
    rows = [(float(r["ra"]), float(r["declination"]), f'{r["name_prefix"]} {r["name"]}')
            for r in csv.DictReader(lines[start:]) if r.get("ra")]
    np.savez_compressed(f, ra=[r[0] for r in rows], dec=[r[1] for r in rows], name=[r[2] for r in rows])


def tns_match(home, ra, dec, radius=3.0):
    f = home / "tns.npz"
    if not f.exists():
        return "not checked", None
    age = (time.time() - f.stat().st_mtime) / 3600
    if age > 48:
        return f"not checked (local copy is {age:.0f} h old)", None
    z = np.load(f)
    dra = (z["ra"] - ra + 180) % 360 - 180
    d = np.hypot(dra * np.cos(np.radians(dec)), z["dec"] - dec) * 3600
    i = int(d.argmin())
    if d[i] <= radius:
        return f'{z["name"][i]} at {d[i]:.2f} arcsec', str(z["name"][i])
    return f"no match within {radius:g} arcsec (daily copy, {age:.0f} h old)", None


def stars(ra, dec):
    """SIMBAD and Gaia DR3. Returns (notes, is_star)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    p, notes, star = SkyCoord(ra, dec, unit="deg"), {}, False
    try:
        from astroquery.simbad import Simbad
        t = Simbad.query_region(p, radius=2 * u.arcsec)
        notes["SIMBAD"] = ", ".join(str(x) for x in t["main_id"]) if t is not None and len(t) else "no match within 2 arcsec"
    except Exception as e:
        notes["SIMBAD"] = f"not checked ({type(e).__name__})"
    try:
        from astroquery.vizier import Vizier
        t = Vizier(columns=["Source", "Gmag", "Plx", "e_Plx", "PM", "e_pmRA"]).query_region(
            p, radius=1 * u.arcsec, catalog="I/355/gaiadr3")
        if len(t) and len(t[0]):
            g = t[0][0]
            v = lambda k: float(np.ma.filled(np.ma.asarray(g[k], float), np.nan))
            star = bool(v("PM") > 5 * v("e_pmRA") or v("Plx") > 5 * v("e_Plx"))
            notes["Gaia DR3"] = f'{g["Source"]}, G={v("Gmag"):.2f}' + (", moving: Milky Way star" if star else "")
        else:
            notes["Gaia DR3"] = "no match within 1 arcsec"
    except Exception as e:
        notes["Gaia DR3"] = f"not checked ({type(e).__name__})"
    return notes, star
