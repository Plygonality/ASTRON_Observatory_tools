"""Peak private memory of the main steps.

    python benchmarks/memory.py STEP [CHANNELS] [PIXELS]

Private memory is what a process really occupies. Pages of memory-mapped files are not counted, because the system can drop them at any time. Linux only.
"""

from __future__ import annotations

import sys
import tempfile
import threading
import time
from pathlib import Path

import numpy as np

from achird_radio.core.image import Beam, read_image, write_planes
from achird_radio.core.simulate import noise_image

BLOCK = 100e6  # max_bytes
STEPS = ("moments", "contsub", "contsub_auto", "source_mask", "rm_synthesis", "find_sources")


def private_gb() -> float:
    with open("/proc/self/status", encoding="ascii") as f:
        return next(int(x.split()[1]) for x in f if x.startswith("RssAnon")) / 1e6


def make_cube(path: Path, channels: int, pixels: int) -> None:
    freq = 1.42e9 - 1e4 * np.arange(channels)
    one = noise_image(10.0, 40.0, pixels, 4.0, Beam(20.0, 20.0, 0.0), 1e-3, freq[0], 0)
    like = one.replace(data=np.broadcast_to(one.data, (channels, pixels, pixels)), freq=freq)
    write_planes(path, like, (np.roll(one.data, 7 * k, 0) for k in range(channels)))


def run(step: str, path: Path, tmp: Path) -> None:
    from achird_radio.polarimetry import rmsynth
    from achird_radio.source_finding.gaussfit import find_sources
    from achird_radio.spectral import cube as C

    c = read_image(path)
    if step == "moments":
        C.moments(c, rms=np.full(len(c.data), 1e-3), max_bytes=BLOCK)
    elif step == "contsub":
        C.contsub(c, slice(10, 20), max_bytes=BLOCK, path=tmp / "line.fits")
    elif step == "contsub_auto":
        C.contsub_auto(c, n_iter=1)
    elif step == "source_mask":
        C.source_mask(c, rms=np.full(len(c.data), 1e-3))
    elif step == "rm_synthesis":
        rmsynth.synthesize_cubes(path, path, tmp / "rm", phi=np.linspace(-50, 50, 101), max_bytes=BLOCK, clean_sigma=None)
    elif step == "find_sources":
        find_sources(c.replace(data=np.asarray(c.data[0]), freq=c.freq[:1]))
    else:
        raise SystemExit(f"Unknown step {step}; available: {', '.join(STEPS)}")


def main() -> None:
    step, channels, pixels = sys.argv[1], int((sys.argv[2:] or [128])[0]), int((sys.argv[3:] or [700])[0])
    if step == "find_sources":
        channels = 2
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "cube.fits"
        make_cube(path, channels, pixels)
        peak, stop = [private_gb()], threading.Event()
        base = peak[0]

        def watch() -> None:
            while not stop.wait(0.005):
                peak[0] = max(peak[0], private_gb())

        w = threading.Thread(target=watch, daemon=True)
        w.start()
        t0 = time.perf_counter()
        run(step, path, Path(d))
        stop.set()
        w.join()
        size = (1 if step == "find_sources" else channels) * pixels**2 * 4 / 1e9
        print(f"{step}: data {size:.2f} GB, peak {peak[0]:.2f} GB, {peak[0] - base:.2f} GB above the start, {time.perf_counter() - t0:.1f} s")


if __name__ == "__main__":
    main()
