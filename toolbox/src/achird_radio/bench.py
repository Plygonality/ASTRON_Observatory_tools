"""Speed and memory of the main steps on this machine.

Every benchmark runs its step at one size that takes about a second, reports the rate, and lets :func:`estimate` scale it to real data. Rates depend on the machine, so run ``achird-radio bench`` where the data will be processed.
"""

from __future__ import annotations

import os
import platform
import time
from collections.abc import Callable

import numpy as np
from astropy.table import Table

from achird_radio import _kernels
from achird_radio.core.errors import InvalidDataError


def _best(f: Callable[[], object], repeat: int = 3) -> float:
    """Shortest of several runs: other programs can only make a run slower."""
    t = []
    for _ in range(repeat):
        t0 = time.perf_counter()
        f()
        t.append(time.perf_counter() - t0)
    return min(t)


def _uvw(n: int, r: np.random.Generator, length_m: float = 40e3) -> np.ndarray:
    return np.c_[r.normal(0, length_m / 2.5, (n, 2)), r.normal(0, length_m / 25, n)]


def predict() -> tuple[str, float, float, str]:
    from achird_radio.calibration.skymodel import Component, SkyModel

    r = np.random.default_rng(0)
    n, nf, ns = 20000, 16, 50
    freq, uvw = np.linspace(120e6, 168e6, nf), _uvw(n, r)
    sky = SkyModel([Component(180 + float(x), 50 + float(y), 1.0, 144e6) for x, y in r.uniform(-1, 1, (ns, 2))])
    t = _best(lambda: sky.predict(uvw, freq, 180.0, 50.0))
    return "visibilities × sources", n * nf * ns, t, "prediction by direct Fourier transform"


def gridding() -> tuple[str, float, float, str]:
    from achird_radio.imaging.quicklook import grid_image

    r = np.random.default_rng(0)
    n, nf = 100000, 16
    freq = np.linspace(120e6, 168e6, nf)
    vis, w = np.ones((n, nf), np.complex64), np.ones((n, nf), np.float32)
    uvw = _uvw(n, r)
    t = _best(lambda: grid_image(uvw, freq, vis, w, 2048, 3.0, 1e-5))
    return "visibilities", n * nf, t, "gridding with w-correction, 2048² pixels, accuracy 1e-5"


def flagging() -> tuple[str, float, float, str]:
    from achird_radio.calibration.flagging import flag_dynamic_spectra

    a = np.random.default_rng(0).rayleigh(size=(100, 1000, 64)).astype(np.float32)
    t = _best(lambda: flag_dynamic_spectra(a))
    return "visibilities", a.size, t, "SumThreshold flagging"


def rm_synthesis() -> tuple[str, float, float, str]:
    from achird_radio.polarimetry import rmsynth

    r = np.random.default_rng(0)
    s = rmsynth.setup(np.linspace(120e6, 168e6, 480))
    phi = rmsynth.phi_axis(s, 150.0)
    q = r.normal(size=(480, 4096)).astype(np.float32)
    t = _best(lambda: rmsynth.synthesize(q, q, s, phi))
    return "pixels × channels × depths", 480 * 4096 * len(phi), t, "RM synthesis"


def dedispersion() -> tuple[str, float, float, str]:
    from achird_radio.time_domain import singlepulse as S

    fb = S.simulate(n_time=16384, seed=0)
    dms = S.dm_plan(fb, 1000.0)
    shift = np.round((S.dispersion_delay(dms[:, None], fb.freq[None]) - S.dispersion_delay(dms[:, None], fb.freq.max())) / fb.tsamp).astype(np.int64)
    data = np.ascontiguousarray(fb.data, np.float32)
    t = _best(lambda: _kernels.dedisperse(data, shift))
    return "samples × channels × DMs", fb.data.size * len(dms), t, "incoherent dedispersion"


def source_finding() -> tuple[str, float, float, str]:
    from achird_radio.core.image import Beam
    from achird_radio.core.simulate import convolve, noise_image
    from achird_radio.source_finding.gaussfit import find_sources

    img = noise_image(180.0, 50.0, 1024, 1.5, Beam(6.0, 6.0, 0.0), 1e-4, 144e6, 0)
    r = np.random.default_rng(0)
    m = np.zeros(img.data.shape)
    m[r.integers(20, 1000, 200), r.integers(20, 1000, 200)] = 3e-3
    img.data = img.data + convolve(m, img)
    t = _best(lambda: find_sources(img), 1)
    return "pixels", img.data.size, t, "built-in source finder, 200 sources in 1024² pixels"


BENCHMARKS: dict[str, Callable[[], tuple[str, float, float, str]]] = {f.__name__: f for f in (predict, gridding, flagging, rm_synthesis, dedispersion, source_finding)}


def run(names: list[str] | None = None) -> Table:
    """Run benchmarks and return their rates in millions of units per second."""
    rows = []
    for n in names or list(BENCHMARKS):
        if n not in BENCHMARKS:
            raise InvalidDataError(f"Unknown benchmark {n!r}; available: {list(BENCHMARKS)}.")
        unit, size, t, what = BENCHMARKS[n]()
        rows.append((n, what, unit, size, round(t, 4), round(size / t / 1e6, 2)))
    t = Table(rows=rows, names=("benchmark", "step", "unit", "size", "seconds", "million_per_s"))
    t.meta.update(cpu_count=os.cpu_count(), machine=platform.machine(), python=platform.python_version(), numpy=np.__version__)
    return t


def estimate(rate_million_per_s: float, size: float) -> float:
    """Hours for ``size`` units at a measured rate. Reading and writing files come on top."""
    return size / (rate_million_per_s * 1e6) / 3600
