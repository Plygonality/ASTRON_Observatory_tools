"""Build light curves from overlapping catalogues of one filter, then pick sources that changed.

Every catalogue is tied to the newest one (the anchor): astrometric shift, flux ratio and
error inflation all come from the common sources, so calibration differences between
exposures do not turn into candidates."""
import numpy as np
from scipy.spatial import ConvexHull, QhullError, cKDTree
from .catalog import project, unproject

MATCH, LOOSE = 0.15, 0.40           # arcsec
WIDE = 1.2                          # arcsec. In Roman's catalogues, pieces of diffraction spikes are 1.4 to 2 wide and point sources 0.3 to 0.6


def mag(f):
    return 31.4 - 2.5 * np.log10(f)     # nJy to AB


class Cat:
    def __init__(self, meta, arr, ra0, dec0):
        self.meta, self.mjd = meta, meta["mjd"]
        self.x, self.y = project(arr["ra"], arr["dec"], ra0, dec0)
        self.f, self.e = arr["flux"].astype(float), arr["err"].astype(float)
        self.shift = np.zeros(2)
        self.ext, self.bad = arr["ext"], arr["bad"]
        self.fwhm = arr.get("fwhm", np.zeros(len(self.f)))      # catalogues that an older version read lack it
        # depth: what a source needs to reach SNR 5 given the typical faint-source error
        faint = self.f < np.median(self.f)
        self.limit = 5 * float(np.median(self.e[faint])) if faint.any() else np.inf

    def finish(self):
        self.xy = np.c_[self.x, self.y]
        self.tree = cKDTree(self.xy)
        self.hull = ConvexHull(self.xy).equations

    def inside(self, xy, edge):
        return (xy @ self.hull[:, :2].T + self.hull[:, 2] < -edge).all(1)


def calibrate(c, a):
    """Tie catalogue c to anchor a. Returns False when they cannot be compared."""
    t = cKDTree(np.c_[a.x, a.y])
    good = np.flatnonzero((c.f > 20 * c.e) & ~c.bad)
    if len(good) < 15:
        return False
    # 2D histogram peak first, so a shift bigger than the source spacing is still found
    pairs = t.query_ball_point(np.c_[c.x, c.y][good], 1.5)
    d = np.array([(a.x[j] - c.x[i], a.y[j] - c.y[i]) for i, js in zip(good, pairs) for j in js])
    if len(d) < 10:
        return False
    h, ex, ey = np.histogram2d(d[:, 0], d[:, 1], bins=30, range=[[-1.5, 1.5]] * 2)
    ix, iy = np.unravel_index(h.argmax(), h.shape)
    s = np.array([ex[ix] + .05, ey[iy] + .05])
    for r in (0.2, 0.1):
        s = np.median(d[np.hypot(*(d - s).T) < r], axis=0)
    c.x, c.y, c.shift = c.x + s[0], c.y + s[1], s
    dist, j = t.query(np.c_[c.x, c.y][good], distance_upper_bound=MATCH)
    m = np.isfinite(dist)
    m[m] &= (a.f[j[m]] > 20 * a.e[j[m]]) & ~a.bad[j[m]]
    if m.sum() < 10:
        return False
    k = float(np.median(a.f[j[m]] / c.f[good][m]))
    if not 0.2 < k < 5:
        return False
    c.f, c.e, c.limit = c.f * k, c.e * k, c.limit * k
    return True


def field(anchor, others, ra0, dec0, load, P):
    """Return (candidates, number of sources tested) inside the anchor footprint."""
    a = Cat(anchor, load(anchor["name"]), ra0, dec0)
    if len(a.x) < 20:
        return [], 0
    cats = [a]
    for o in others:
        arr = load(o["name"])
        if len(arr["ra"]) < 20:
            continue
        c = Cat(o, arr, ra0, dec0)
        if calibrate(c, a):
            cats.append(c)
    try:
        for c in cats:
            c.finish()
    except QhullError:
        return [], 0
    cats.sort(key=lambda c: c.mjd)
    t = np.array([c.mjd for c in cats])
    ep = np.r_[0, np.cumsum(np.diff(t) > P["epoch_gap_days"])]
    if ep[-1] == 0:
        return [], 0

    # master list: anchor sources plus everything seen elsewhere that the anchor lacks
    M = a.xy
    for c in cats:
        if c is not a:
            M = np.vstack([M, c.xy[~np.isfinite(cKDTree(M).query(c.xy, distance_upper_bound=MATCH)[0])]])
    M = M[a.inside(M, P["edge_arcsec"])]
    # report positions in the average frame of all exposures, not the anchor's own pointing
    frame = np.median([c.shift for c in cats], axis=0)
    n, k = len(M), len(cats)
    F, E = np.full((n, k), np.nan), np.full((n, k), np.nan)
    COV, LOOSEHIT = np.zeros((n, k), bool), np.zeros((n, k), bool)
    BAD, EXT, FWHM = np.zeros((n, k), bool), np.zeros((n, k), bool), np.full((n, k), np.nan)
    for i, c in enumerate(cats):
        COV[:, i] = c.inside(M, P["edge_arcsec"])
        d, j = c.tree.query(M, distance_upper_bound=LOOSE)
        near = np.isfinite(d)
        hit = d <= MATCH
        LOOSEHIT[:, i] = near & ~hit
        jj = j[hit]
        F[hit, i], E[hit, i] = c.f[jj], c.e[jj]
        BAD[hit, i], EXT[hit, i], FWHM[hit, i] = c.bad[jj], c.ext[jj], c.fwhm[jj]

    F[BAD] = E[BAD] = np.nan            # flagged measurements are neither detection nor non-detection
    ne = ep[-1] + 1
    det = np.isfinite(F)
    lim = np.array([c.limit for c in cats])
    mean, err = np.full((n, ne), np.nan), np.full((n, ne), np.nan)
    nd, nmiss, elim = np.zeros((n, ne), int), np.zeros((n, ne), int), np.full(ne, np.nan)
    for e in range(ne):
        s = ep == e
        w = np.where(det[:, s], 1 / E[:, s] ** 2, 0)
        W = w.sum(1)
        nd[:, e] = det[:, s].sum(1)
        nmiss[:, e] = (COV[:, s] & ~det[:, s] & ~LOOSEHIT[:, s] & ~BAD[:, s]).sum(1)
        with np.errstate(all="ignore"):
            mean[:, e] = np.where(W > 0, (w * np.nan_to_num(F[:, s])).sum(1) / W, np.nan)
            scat = np.sqrt((w * (np.nan_to_num(F[:, s]) - mean[:, [e]]) ** 2).sum(1) / W / np.maximum(nd[:, e] - 1, 1))
            err[:, e] = np.sqrt(1 / W + scat ** 2 + (P["mag_floor"] / 1.0857 * mean[:, e]) ** 2)
        elim[e] = np.median(lim[s])

    # inflate errors until ordinary bright sources agree between epochs
    for e in range(ne - 1):
        q = (nd[:, e] > 0) & (nd[:, -1] > 0) & (mean[:, e] > 20 * err[:, e])
        if q.sum() > 30:
            z = (mean[q, e] - mean[q, -1]) / np.hypot(err[q, e], err[q, -1])
            err[:, e] *= max(1.0, float(1.4826 * np.median(np.abs(z - np.median(z)))))

    out = []
    m = P["min_exposures"]
    for i in range(n):
        D = [e for e in range(ne) if nd[i, e] >= m and mean[i, e] > 0]
        if not D:
            continue
        hi = max(D, key=lambda e: mean[i, e])
        if mean[i, hi] / err[i, hi] < P["min_snr"]:
            continue
        # Roman's catalogues miss about 1 in 100 bright sources, mostly where the diffraction spike of a star crosses them.
        # A source that is also missed while it is bright did not vanish: there the catalogue is no evidence of absence.
        missed = any(nd[i, e] and nmiss[i, e] and mean[i, e] > 2 * elim[e] for e in range(ne))
        wide = np.median(FWHM[i, det[i]]) > WIDE        # something new that wide is a piece of a spike, not a point source
        gone = [] if missed or wide else [e for e in range(ne) if nd[i, e] == 0 and nmiss[i, e] >= m and mean[i, hi] > 2 * elim[e]]
        kind = None
        if gone:
            lo = min(gone, key=lambda e: elim[e])
            dm = float(mag(elim[lo]) - mag(mean[i, hi]))
            sig = float(mean[i, hi] / err[i, hi])
            kind = "appeared" if lo < hi else "vanished"
        elif len(D) > 1:
            lo = min(D, key=lambda e: mean[i, e])
            dm = float(mag(mean[i, lo]) - mag(mean[i, hi]))
            sig = float((mean[i, hi] - mean[i, lo]) / np.hypot(err[i, hi], err[i, lo]))
            if dm >= P["min_delta_mag"] and sig >= P["min_sigma"]:
                kind = "brightened" if lo < hi else "faded"
        if not kind:
            continue
        # position from detections only, plus how much it wanders
        px = []
        for c_i in np.flatnonzero(det[i]):
            d, j = cats[c_i].tree.query(M[i])
            px.append(cats[c_i].xy[j])
        px = np.array(px)
        pos = np.median(px, axis=0)
        ra, dec = unproject(*(pos - frame), ra0, dec0)
        times = t[(ep == hi) & det[i]]
        # nearest extended neighbour as a possible host, nearest bright source as an artefact risk
        dn, jn = a.tree.query(pos, k=min(12, len(a.x)), distance_upper_bound=8)
        host = blend = None
        for d, j in zip(np.atleast_1d(dn), np.atleast_1d(jn)):
            if not np.isfinite(d) or d <= MATCH:
                continue
            if a.ext[j] and host is None:
                host = round(float(d), 2)
            if blend is None and a.f[j] > 30 * mean[i, hi] and d < 3:
                blend = round(float(d), 2)
        flags = []
        if (nd[i] > 0).sum() == 1 and (times.max() - times.min()) * 24 < 0.5:      # what stays in place for days is not one
            flags.append("short time span in the bright epoch: a slow Solar System object is possible")
        if blend is not None:
            flags.append(f"source more than 30x brighter {blend} arcsec away: artefact or blending risk")
        if EXT[i].sum() > det[i].sum() / 2:
            flags.append("measured as extended: galaxy nucleus or bad deblend possible")
        if ((LOOSEHIT[i]) & COV[i]).any():
            flags.append("displaced match in some exposures: blend or motion possible")
        first = int(np.flatnonzero(det[i])[0])
        nond = [q for q in range(first) if COV[i, q] and not LOOSEHIT[i, q] and not BAD[i, q]]
        out.append(dict(
            ra=float(ra), dec=float(dec), filter=anchor["filter"], program=anchor["program"],
            kind=kind, delta_mag=round(dm, 3), lower_limit=bool(gone), sigma=round(sig, 1),
            host_arcsec=host, flags=flags,
            lc=[dict(mjd=c.mjd, name=c.meta["name"],
                     mag=round(float(mag(F[i, q])), 3) if det[i, q] and F[i, q] > 0 else None,
                     err=round(float(1.0857 * E[i, q] / F[i, q]), 3) if det[i, q] and F[i, q] > 0 else None,
                     limit=round(float(mag(c.limit)), 2))
                for q, c in enumerate(cats) if det[i, q] or (COV[i, q] and not BAD[i, q] and not LOOSEHIT[i, q])],
            last_nondetection=dict(mjd=cats[nond[-1]].mjd, limit=round(float(mag(cats[nond[-1]].limit)), 2)) if nond else None))
    return out, n


def score(c, n_filters=1):
    """Order of looking, not a probability. Two thirds of all sources in Roman's catalogues are called extended, so that flag costs nothing."""
    s = 1 + min(c["delta_mag"], 3) + min(np.log10(max(c["sigma"], 1)), 2)
    s += 1 if c["host_arcsec"] is not None and c["host_arcsec"] < 4 else 0
    s += 1.5 * (n_filters - 1)
    return round(float(s - 1.2 * sum(not f.startswith("measured as extended") for f in c["flags"])), 2)
