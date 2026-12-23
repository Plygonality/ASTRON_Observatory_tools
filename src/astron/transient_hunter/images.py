"""Before/after cutouts from the calibrated images. About 200 MB per image, so only for the best candidates."""
import logging
import numpy as np

log = logging.getLogger("hunter")


def pick(c):
    d = [p for p in c["lc"] if p["mag"] is not None]
    hi = min(d, key=lambda p: p["mag"])
    miss = [p for p in c["lc"] if p["mag"] is None]
    lo = max(miss, key=lambda p: p["limit"]) if miss else max(d, key=lambda p: p["mag"])
    return hi, lo


def stamp(model, ra, dec, half=30):
    roman = getattr(model, "tree", {}).get("roman", model) if hasattr(model, "tree") else model
    meta = roman["meta"] if not hasattr(roman, "meta") else roman.meta
    data = roman["data"] if not hasattr(roman, "data") else roman.data
    wcs = meta["wcs"] if not hasattr(meta, "wcs") else meta.wcs
    a = np.asarray(getattr(data, "value", data), float)
    x, y = (int(round(float(v))) for v in wcs.invert(ra, dec))
    out = np.full((2 * half + 1,) * 2, np.nan)
    ys, xs = np.mgrid[y - half:y + half + 1, x - half:x + half + 1]
    ok = (ys >= 0) & (xs >= 0) & (ys < a.shape[0]) & (xs < a.shape[1])
    out[ok] = a[ys[ok], xs[ok]]
    return out


def make(mast, c, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(7, 3.8), facecolor="#0b0b0b")
    for A, p, lab in zip(ax, pick(c), ("bright", "faint or absent")):
        m = mast.image(p["name"])
        s = stamp(m, c["ra"], c["dec"])
        if hasattr(m, "close"):
            m.close()
        lo, hi = np.nanpercentile(s, [5, 99.5])
        A.imshow(s, origin="lower", cmap="gray", vmin=lo, vmax=hi)
        for q in ((30, 36, 30, 42), (36, 30, 42, 30)):
            A.plot([q[0], q[2]], [q[1], q[3]], color="w", lw=1)
        A.set_title(f'{lab}: MJD {p["mjd"]:.2f}\n' + (f'{p["mag"]:.2f} AB' if p["mag"] else f'> {p["limit"]:.2f} AB'), color="w", fontsize=9)
        A.axis("off")
    fig.savefig(path, dpi=110, bbox_inches="tight", facecolor="#0b0b0b")
    plt.close(fig)
