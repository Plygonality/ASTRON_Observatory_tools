"""Look at the best candidates in the calibrated images of both dates. About 200 MB per image."""
import logging
import numpy as np

log = logging.getLogger("hunter")
SPIKE = 0.55            # real Roman images: diffraction spikes 0.71 to 1.04, point sources up to 0.40


def pick(c, gap=0.5):
    """The brightest detection, and the deepest exposure of a date without any. If every date has one: the faintest detection."""
    lc = sorted(c["lc"], key=lambda p: p["mjd"])
    epoch = np.r_[0, np.cumsum(np.diff([p["mjd"] for p in lc]) > gap)]
    hi = min((p for p in lc if p["mag"] is not None), key=lambda p: p["mag"])
    seen = {e for e, p in zip(epoch, lc) if p["mag"] is not None}
    miss = [p for e, p in zip(epoch, lc) if e not in seen]
    lo = max(miss, key=lambda p: p["limit"]) if miss else max((p for p in lc if p["mag"] is not None), key=lambda p: p["mag"])
    return hi, lo


def stamp(model, ra, dec, half=30):
    """The surroundings of a position in nJy per pixel. Pixels that the pipeline calls unusable are NaN."""
    roman = getattr(model, "tree", {}).get("roman", model) if hasattr(model, "tree") else model
    get = lambda o, k: o[k] if not hasattr(o, k) else getattr(o, k)
    meta = get(roman, "meta")
    data, dq = (np.asarray(getattr(v, "value", v)) for v in (get(roman, "data"), get(roman, "dq")))
    ph = get(meta, "photometry")
    njy = float(get(ph, "conversion_megajanskys")) * float(get(ph, "pixel_area")) * 1e15
    x, y = (int(round(float(v))) for v in get(meta, "wcs").invert(ra, dec))
    out = np.full((2 * half + 1,) * 2, np.nan)
    ys, xs = np.mgrid[y - half:y + half + 1, x - half:x + half + 1]
    ok = (ys >= 0) & (xs >= 0) & (ys < data.shape[0]) & (xs < data.shape[1])
    out[ok] = np.where(dq[ys[ok], xs[ok]] & 1, np.nan, data[ys[ok], xs[ok]].astype(float) * njy)
    return out


def measure(s):
    """Flux and error (nJy) of what is in the middle of a stamp, and how much it looks like a line: 0 for a point, 1 for a diffraction spike."""
    from scipy.ndimage import map_coordinates
    h = s.shape[0] // 2
    y, x = np.mgrid[-h:h + 1, -h:h + 1]
    r = np.hypot(x, y)
    a, ring = r <= 2.5, s[(r >= 5) & (r <= 9)]
    if np.isfinite(s[a]).mean() < 0.8 or np.isfinite(ring).mean() < 0.5:
        raise ValueError("too few usable pixels")
    sky = np.nanmedian(ring)
    flux, err = np.nansum(s[a] - sky), 1.4826 * np.nanmedian(np.abs(ring - sky)) * np.sqrt(a.sum())
    q = np.nan_to_num(s - np.nanmedian(s[(r >= 10) & (r <= 20)]))
    core, d, line = q[r <= 1.5].mean(), np.arange(4, 9), 0.0
    for t in np.linspace(0, np.pi, 36, endpoint=False):     # a line goes on at both sides
        line = max(line, min(np.median(map_coordinates(q, [h + k * d * np.sin(t), h + k * d * np.cos(t)], order=1)) for k in (1, -1)))
    return float(flux), float(err), float(line / core) if core > 0 else 0.0


def compare(bright, faint, min_delta_mag):
    """What two stamps say about a change: ``artefact``, ``note``, and ``delta_mag`` if the source is visible on both dates."""
    f1, e1, line = measure(bright)
    f0, e0, _ = measure(faint)
    text = f"{f1:.0f} +/- {e1:.0f} nJy and {f0:.0f} +/- {e0:.0f} nJy"
    if line > SPIKE:
        return dict(artefact=True, delta_mag=None, note=f"a line, such as the diffraction spike of a bright star, and not a point source ({text})")
    if f1 < 5 * e1:
        return dict(artefact=False, delta_mag=None, note=f"not checked (too faint in the image to measure: {text})")
    dm = 2.5 * np.log10(f1 / f0) if f0 > 3 * e0 else None
    if f1 - f0 < 3 * np.hypot(e1, e0) or dm is not None and dm < min_delta_mag:
        return dict(artefact=True, delta_mag=dm, note=f"no change: the source is there on both dates, but the catalogue misses it on one ({text})")
    return dict(artefact=False, delta_mag=dm, note=f"changed by {dm:.2f} mag ({text})" if dm is not None else f"visible on one date only ({text})")


def make(mast, c, path, cfg):
    """Save the picture of both dates, and return what :func:`compare` says."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(7, 3.8), facecolor="#0b0b0b")
    stamps = []
    try:
        for A, p, lab in zip(ax, pick(c, cfg["epoch_gap_days"]), ("bright", "faint or absent")):
            m = mast.image(p["name"])
            s = stamp(m, c["ra"], c["dec"])
            if hasattr(m, "close"):
                m.close()
            stamps.append(s)
            lo, hi = np.nanpercentile(s, [5, 99.5])
            A.imshow(s, origin="lower", cmap="gray", vmin=lo, vmax=hi)
            for q in ((30, 36, 30, 42), (36, 30, 42, 30)):
                A.plot([q[0], q[2]], [q[1], q[3]], color="w", lw=1)
            A.set_title(f'{lab}: MJD {p["mjd"]:.2f}\n' + (f'{p["mag"]:.2f} AB' if p["mag"] is not None else f'> {p["limit"]:.2f} AB') + " in the catalogue", color="w", fontsize=9)
            A.axis("off")
        fig.savefig(path, dpi=110, bbox_inches="tight", facecolor="#0b0b0b")
    finally:
        plt.close(fig)
    return compare(*stamps, cfg["min_delta_mag"])
