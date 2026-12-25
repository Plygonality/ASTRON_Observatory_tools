"""Chunk planning and parallel maps for data larger than memory.

Backends: ``serial``, ``threads`` (NumPy, SciPy and the C++ kernels release the GIL), ``processes`` (joblib) and
``mpi`` (run the script under ``mpiexec``). Results come back in input order and do not depend on the backend.
"""

from __future__ import annotations

import os
import sys
from collections.abc import Callable, Iterable, Iterator, Sequence
from typing import Any

import numpy as np

from achird_radio.core.errors import InvalidDataError, need


def available_memory() -> int:
    """Memory this process may use, in bytes. Honours a cgroup limit, as set for batch jobs and containers."""
    limits = []
    try:
        with open("/proc/meminfo", encoding="ascii") as fh:
            limits += [int(line.split()[1]) * 1024 for line in fh if line.startswith("MemAvailable:")]
    except OSError:
        pass
    try:
        with open("/sys/fs/cgroup/memory.max", encoding="ascii") as fh, \
             open("/sys/fs/cgroup/memory.current", encoding="ascii") as cur:
            text = fh.read().strip()
            if text != "max":
                limits.append(max(0, int(text) - int(cur.read())))
    except (OSError, ValueError):
        pass
    if sys.platform == "win32":
        limits.append(_windows_memory())
    return min(limits) if limits else 4 * 1024**3


def _windows_memory() -> int:
    import ctypes

    class Status(ctypes.Structure):  # MEMORYSTATUSEX
        _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong), *[(n, ctypes.c_ulonglong) for n in ("total", "available", "total_page", "available_page", "total_virtual", "available_virtual", "extended")]]

    s = Status(length=ctypes.sizeof(Status))
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s)):
        raise OSError("Windows did not report its free memory.")
    return int(s.available)


def plan_chunks(n: int, bytes_per_item: float, memory_fraction: float = 0.25, max_bytes: float | None = None,
                multiple_of: int = 1, workers: int = 1) -> list[slice]:
    """Split ``n`` items so that ``workers`` simultaneous chunks fit in the memory budget."""
    if n < 0 or bytes_per_item <= 0:
        raise InvalidDataError("plan_chunks needs n >= 0 and bytes_per_item > 0.")
    budget = available_memory() * memory_fraction if max_bytes is None else max_bytes
    size = max(1, int(budget / max(1, workers) / bytes_per_item))
    size = max(multiple_of, size // multiple_of * multiple_of)
    return [slice(i, min(n, i + size)) for i in range(0, n, size)]


def pmap(func: Callable[..., Any], items: Iterable[Any], backend: str = "threads", workers: int | None = None) -> list[Any]:
    items = list(items)
    workers = min(workers or os.cpu_count() or 1, max(1, len(items)))
    if backend == "serial" or workers == 1 and backend in ("threads", "processes"):
        return [func(x) for x in items]
    if backend in ("threads", "processes"):
        from joblib import Parallel, delayed

        return Parallel(n_jobs=workers, backend="threading" if backend == "threads" else "loky")(delayed(func)(x) for x in items)
    if backend == "mpi":
        comm = need("mpi4py.MPI", "mpi", "the MPI backend").COMM_WORLD
        mine = [(i, func(x)) for i, x in enumerate(items) if i % comm.Get_size() == comm.Get_rank()]
        merged = dict(p for part in comm.allgather(mine) for p in part)
        return [merged[i] for i in range(len(items))]
    raise InvalidDataError(f"unknown backend {backend!r}; use serial, threads, processes or mpi.")


def iter_image_tiles(shape: Sequence[int], tile: int, overlap: int = 0) -> Iterator[tuple[tuple[slice, slice], tuple[slice, slice]]]:
    """Yield ``(padded, core)`` slices. Results computed on the padded tile are kept only inside the core."""
    ny, nx = shape
    for y in range(0, ny, tile):
        for x in range(0, nx, tile):
            core = (slice(y, min(ny, y + tile)), slice(x, min(nx, x + tile)))
            padded = tuple(slice(max(0, s.start - overlap), min(n, s.stop + overlap)) for s, n in zip(core, (ny, nx)))
            yield padded, core


def split_evenly(n: int, parts: int) -> list[slice]:
    edges = np.linspace(0, n, min(parts, max(n, 1)) + 1).astype(int)
    return [slice(a, b) for a, b in zip(edges[:-1], edges[1:]) if b > a]
