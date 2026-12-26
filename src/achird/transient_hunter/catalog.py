import re
import numpy as np
import pyarrow.parquet as pq


def slim(src, dst):
    """Keep the few columns we need. The full files are far larger."""
    f = pq.ParquetFile(src)
    names = f.schema_arrow.names

    def pick(*pats):
        for p in pats:
            for n in names:
                if re.fullmatch(p, n, re.I):
                    return n

    want = {"ra": pick("ra"), "dec": pick("dec"),
            "flux": pick("psf_flux", r"psf_f\d{3}_flux"), "err": pick("psf_flux_err", r"psf_f\d{3}_flux_err"),
            "ext": pick("is_extended", r"is_extended_f\d{3}"), "fwhm": pick("fwhm", r"fwhm_f\d{3}"),
            "wflag": pick("warning_flags"), "iflag": pick("image_flags"), "pflag": pick("psf_flags", r"psf_flags_f\d{3}")}
    missing = [k for k in ("ra", "dec", "flux", "err") if not want[k]]
    if missing:
        raise ValueError(f"catalogue lacks {missing}; columns start {names[:12]}")
    t = f.read(columns=[v for v in want.values() if v])
    get = lambda k, d: (np.asarray(t[want[k]].to_numpy(zero_copy_only=False), float) if want[k]
                        else np.full(t.num_rows, d, float))
    a = {k: get(k, 0.0) for k in want}
    ok = np.isfinite(a["ra"]) & np.isfinite(a["dec"]) & np.isfinite(a["flux"]) & (a["err"] > 0)
    bad = np.nan_to_num(a["wflag"], nan=1) + np.nan_to_num(a["iflag"], nan=1) + np.nan_to_num(a["pflag"], nan=1) != 0
    np.savez_compressed(dst, ra=a["ra"][ok], dec=a["dec"][ok], flux=a["flux"][ok].astype("f4"),
                        err=a["err"][ok].astype("f4"), ext=np.nan_to_num(a["ext"][ok]) > 0, bad=bad[ok],
                        fwhm=np.nan_to_num(a["fwhm"][ok]).astype("f4"))
    ra, dec = a["ra"][ok], a["dec"][ok]
    if len(ra) < 20:
        return len(ra), 0.0, 0.0, 0.0
    ra0 = float(ra[0] + np.median((ra - ra[0] + 180) % 360 - 180)) % 360
    dec0 = float(np.median(dec))
    x, y = project(ra, dec, ra0, dec0)
    return len(ra), ra0, dec0, float(np.hypot(x, y).max() / 3600)


def project(ra, dec, ra0, dec0):
    """Gnomonic projection, arcsec."""
    r, d, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    s = np.degrees(1) * 3600
    return (np.cos(d) * np.sin(r - r0) / c * s,
            (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c * s)


def unproject(x, y, ra0, dec0):
    s = np.degrees(1) * 3600
    x, y, d0 = np.asarray(x) / s, np.asarray(y) / s, np.radians(dec0)
    den = np.cos(d0) - y * np.sin(d0)
    ra = np.radians(ra0) + np.arctan2(x, den)
    dec = np.arctan2(np.sin(d0) + y * np.cos(d0), np.hypot(x, den))
    return np.degrees(ra) % 360, np.degrees(dec)
