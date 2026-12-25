"""Search for single dispersed pulses: pulsars and fast radio bursts.

Incoherent dedispersion runs in the C++ kernel. For large surveys on a GPU use AMBER (built for Apertif), Heimdall or astro-accelerate, and use this module to check their
candidates or to measure the completeness of a search with injected pulses.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from astropy.table import Table
from scipy.ndimage import median_filter, uniform_filter1d

from achird_radio import _kernels
from achird_radio.core.errors import InvalidDataError
from achird_radio.time_domain.filterbank import Filterbank

K_DM = 1 / 2.41e-4  # s MHz² cm³/pc: the rounded constant that pulsar software uses by convention


def dispersion_delay(dm, freq_mhz, ref_mhz=np.inf):
    """Delay in seconds relative to ``ref_mhz``: ``t = DM / 2.41e-4 × (ν⁻² − ν_ref⁻²)``."""
    return K_DM * np.asarray(dm) * (np.asarray(freq_mhz, float) ** -2.0 - np.asarray(ref_mhz, float) ** -2.0)


def smearing(dm, freq_mhz, width_mhz):
    """Dispersion within one channel, in seconds."""
    return 2 * K_DM * np.asarray(dm) * np.asarray(width_mhz) * np.asarray(freq_mhz, float) ** -3.0


def dm_plan(fb: Filterbank, dm_max: float, dm_min: float = 0.0, tolerance: float = 1.25) -> np.ndarray:
    """Trial DMs. Between neighbouring trials the pulse broadens by at most ``tolerance``, for a pulse as narrow as the sampling and channel smearing allow (Levin 2012)."""
    if not 0 <= dm_min < dm_max or tolerance <= 1:
        raise InvalidDataError("Need 0 <= dm_min < dm_max and a tolerance above 1.")
    f, df = float(np.mean(fb.freq)), fb.channel_width
    band = float(np.ptp(fb.freq)) + df
    out = [dm_min]
    while out[-1] < dm_max:
        w = np.hypot(fb.tsamp, smearing(out[-1], f, df))
        step = 2 * np.sqrt(tolerance**2 - 1) * w / (2 * K_DM * band * f**-3.0)  # the largest error is half a step
        out.append(out[-1] + step)
    return np.array(out)


@dataclass(frozen=True)
class SearchConfig:
    threshold: float = 7.0
    max_width_s: float = 0.1
    channel_clip: float = 5.0  # channels whose mean or variance deviates more than this are masked
    zero_dm: bool = True  # subtract the mean over frequency: removes broadband interference, and weakens pulses with low DM
    baseline_s: float = 1.0
    cluster_s: float = 0.05


def clean(fb: Filterbank, cfg: SearchConfig) -> tuple[np.ndarray, np.ndarray]:
    """Normalise channels to zero mean and unit variance, mask outlying ones, and remove the zero-DM signal. Returns data and the mask of good channels."""
    d = np.array(fb.data, np.float32)
    mean, std = d.mean(1), d.std(1)
    good = std > 0
    d1 = np.zeros(len(d))
    d1[good] = np.mean(np.diff(d[good], axis=1) ** 2, 1) / (2 * std[good] ** 2)  # below 1 when a channel has slow variations
    for q in (np.log(np.where(good, std, 1)), d1):
        r = q - median_filter(q, min(31, len(q) // 2 * 2 - 1), mode="nearest")
        s = 1.4826 * np.median(np.abs(r[good] - np.median(r[good])))
        if s > 0:
            good &= np.abs(r - np.median(r[good])) < cfg.channel_clip * max(s, 1e-3)
    if good.sum() < 0.2 * len(good):
        raise InvalidDataError(f"Only {good.sum()} of {len(good)} channels are usable.")
    d[good] = (d[good] - mean[good, None]) / std[good, None]
    d[~good] = 0
    if cfg.zero_dm:
        d[good] -= d[good].mean(0)
    return d, good


def search(fb: Filterbank, dms: np.ndarray, config: SearchConfig | None = None) -> Table:
    """Find pulses above ``threshold`` σ. Returns one row per cluster of detections, at the trial with the highest S/N.

    ``time_s`` is the arrival time at the highest frequency, relative to the start of the data. ``snr_dm0`` is the S/N at the same time without dedispersion; if it is comparable to ``snr``, the event is probably terrestrial.
    The number of independent trials is in the metadata, with the number of false detections expected for Gaussian noise. Real data have more, because of interference.
    """
    from scipy.stats import norm

    cfg = config or SearchConfig()
    d, good = clean(fb, cfg)
    dms = np.asarray(dms, float)
    ftop = float(fb.freq.max())
    delay = np.rint(dispersion_delay(dms[:, None], fb.freq[None, :], ftop) / fb.tsamp).astype(np.int64)
    if delay.max() >= fb.data.shape[1]:
        raise InvalidDataError(f"A pulse at DM {dms.max():.0f} takes {delay.max() * fb.tsamp:.1f} s to cross the band, longer than the data ({fb.data.shape[1] * fb.tsamp:.1f} s).")
    raw = d if not cfg.zero_dm else clean(fb, SearchConfig(channel_clip=cfg.channel_clip, zero_dm=False))[0]
    widths = 2 ** np.arange(0, max(1, int(np.log2(max(1, cfg.max_width_s / fb.tsamp))) + 1))
    base = max(3, int(cfg.baseline_s / fb.tsamp))
    floor = 0.5 * np.sqrt(good.sum())
    rows = []
    dm0 = _norm(raw.sum(0, dtype=float), base, floor)
    for block in np.array_split(np.arange(len(dms)), max(1, int(np.ceil(len(dms) * fb.data.shape[1] * 4 / 256e6)))):
        s = _kernels.dedisperse(d, delay[block])
        for i, ts in zip(block, s):
            z = _norm(ts, base, floor)
            for w in widths:
                if w > len(z) // 4:
                    break
                c = np.cumsum(np.r_[0.0, z])
                b = (c[w:] - c[:-w]) / np.sqrt(w)
                b /= max(1.4826 * np.median(np.abs(b - np.median(b))), 0.5)
                k = np.nonzero(b > cfg.threshold)[0]
                if len(k) > 20000:
                    k = k[np.argsort(-b[k])[:20000]]
                rows += [(i, (j + (w - 1) / 2) * fb.tsamp, w * fb.tsamp, b[j], (dm0[j:j + w].sum() / np.sqrt(w))) for j in k]
    n_t = fb.data.shape[1] - int(delay.max())
    n_trials = float(len(dms) * np.sum(n_t / widths))
    names = ("dm", "time_s", "width_s", "snr", "snr_dm0", "n_members", "dm_index")
    meta = {"n_trials": n_trials, "expected_false": float(n_trials * norm.sf(cfg.threshold)), "threshold": cfg.threshold, "masked_channels": int((~good).sum()), "synthetic": fb.synthetic, "status": "candidates, not confirmed"}
    if not rows:
        return Table(names=names, dtype=("f8", "f8", "f8", "f8", "f8", "i8", "i8"), meta=meta)
    r = np.array(rows)
    r = r[np.argsort(-r[:, 3])]
    used = np.zeros(len(r), bool)
    out = []
    # At a wrong DM a pulse shows up shifted in time by up to the change in band-averaged delay, so members of a cluster lie along a sloping line.
    slope = float(np.mean(dispersion_delay(1.0, fb.freq, ftop)))
    for a in range(len(r)):
        if used[a]:
            continue
        ddm = dms[r[:, 0].astype(int)] - dms[int(r[a, 0])]
        tol = cfg.cluster_s + 0.5 * (r[:, 2] + r[a, 2]) + 0.75 * slope * np.abs(ddm)
        m = ~used & (np.abs(r[:, 1] - r[a, 1]) < tol)
        used |= m
        out.append((dms[int(r[a, 0])], r[a, 1], r[a, 2], r[a, 3], r[a, 4], int(m.sum()), int(r[a, 0])))
    t = Table(rows=out, names=names, meta=meta)
    t["dm"].unit, t["time_s"].unit, t["width_s"].unit = "pc/cm3", "s", "s"
    return t


def _norm(x: np.ndarray, base: int, floor: float) -> np.ndarray:
    """Remove a running mean and scale to unit noise. At the ends the mean is taken over the samples that exist.

    ``floor`` is the smallest noise to accept. The zero-DM filter cancels the sum over channels at DM 0, and dividing by the rounding noise that is left would turn it into detections.
    """
    x = np.asarray(x, float)
    b = min(base, len(x))
    x = x - uniform_filter1d(x, b, mode="constant") / uniform_filter1d(np.ones(len(x)), b, mode="constant")
    m = np.median(x)
    return (x - m) / max(1.4826 * np.median(np.abs(x - m)), floor)


def inject_pulse(fb: Filterbank, dm: float, time_s: float, width_s: float, snr: float, spectral_index: float = 0.0) -> Filterbank:
    """Add a Gaussian pulse (FWHM ``width_s``) whose S/N after ideal dedispersion and matched filtering is ``snr``, given the noise of the data. Channel smearing is included."""
    d = np.array(fb.data, np.float32)
    std = d.std(1)
    t = np.arange(d.shape[1]) * fb.tsamp
    spec = (fb.freq / fb.freq.mean()) ** spectral_index
    spec = spec / np.sqrt(np.mean(spec**2))
    t0 = time_s + dispersion_delay(dm, fb.freq, fb.freq.max())
    sig = np.hypot(np.hypot(width_s, smearing(dm, fb.freq, fb.channel_width)), 0.4 * fb.tsamp) / 2.3548
    # Matched-filter S/N of a Gaussian of peak a and width σ in n channels: a √(n √π σ/Δt)
    amp = snr / np.sqrt(len(fb.freq) * np.sqrt(np.pi) * (width_s / 2.3548) / fb.tsamp)
    for c in range(len(d)):
        k = np.abs(t - t0[c]) < 6 * sig[c]
        d[c, k] += amp * (width_s / 2.3548 / sig[c]) * spec[c] * std[c] * np.exp(-0.5 * ((t[k] - t0[c]) / sig[c]) ** 2)
    return Filterbank(d, fb.freq, fb.tsamp, fb.tstart_mjd, {**fb.header, "synthetic": True})


def simulate(n_chan: int = 384, n_time: int = 16384, tsamp: float = 2.048e-3, f_low: float = 1220.0, f_high: float = 1520.0, seed: int = 0) -> Filterbank:
    """Gaussian noise with the layout of an Apertif time-domain file (384 channels, 2.048 ms). SYNTHETIC."""
    df = (f_high - f_low) / n_chan
    d = np.random.default_rng(seed).normal(96, 10, (n_chan, n_time)).astype(np.float32)
    return Filterbank(d, f_high - df * (np.arange(n_chan) + 0.5), tsamp, 60000.0, {"source_name": "SYNTHETIC", "synthetic": True})


def dedispersed(fb: Filterbank, dm: float, ref_mhz: float | None = None) -> np.ndarray:
    """Dynamic spectrum (channel, time) with the dispersion of ``dm`` removed, for plots. Samples shifted in from outside are NaN."""
    k = np.rint(dispersion_delay(dm, fb.freq, ref_mhz or fb.freq.max()) / fb.tsamp).astype(int)
    out = np.full(fb.data.shape, np.nan, np.float32)
    n = fb.data.shape[1]
    for c, s in enumerate(k):
        if 0 <= s < n:
            out[c, :n - s] = fb.data[c, s:]
    return out
