"""Search-mode data: SIGPROC filterbank files and PSRFITS, including the 1-bit files of the Apertif time-domain releases."""

from __future__ import annotations

import struct
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits

from achird_radio.core.errors import InvalidDataError

_INT = {"telescope_id", "machine_id", "data_type", "barycentric", "pulsarcentric", "nbits", "nsamples", "nchans", "nifs", "nbeams", "ibeam"}
_DBL = {"az_start", "za_start", "src_raj", "src_dej", "tstart", "tsamp", "fch1", "foff", "refdm", "period"}
_STR = {"source_name", "rawdatafile"}


@dataclass
class Filterbank:
    """Total intensity as (channel, time). ``freq`` holds channel centres in MHz, in the order of the data."""

    data: np.ndarray
    freq: np.ndarray
    tsamp: float  # s
    tstart_mjd: float = 0.0
    header: dict[str, Any] = field(default_factory=dict)

    @property
    def synthetic(self) -> bool:
        return bool(self.header.get("synthetic", False))

    @property
    def channel_width(self) -> float:
        return float(abs(self.freq[1] - self.freq[0]))


def unpack(raw: np.ndarray, nbits: int, big_endian_bits: bool = False) -> np.ndarray:
    """Unpack 1, 2 or 4-bit samples. SIGPROC stores the first sample in the lowest bits; PSRFITS in the highest (``big_endian_bits``)."""
    if nbits == 8:
        return raw
    if nbits not in (1, 2, 4):
        raise InvalidDataError(f"{nbits}-bit data are not supported.")
    if nbits == 1:
        return np.unpackbits(raw, bitorder="big" if big_endian_bits else "little")
    n = 8 // nbits
    shifts = np.arange(n) * nbits
    if big_endian_bits:
        shifts = shifts[::-1]
    return ((raw[:, None] >> shifts.astype(np.uint8)) & (2**nbits - 1)).astype(np.uint8).reshape(-1)


def read_sigproc(path: str | Path, start: int = 0, count: int | None = None) -> Filterbank:
    """Read ``count`` samples from sample ``start``; only that part of the file is read."""
    path = Path(path)
    h: dict[str, Any] = {}
    with open(path, "rb") as fh:
        def text() -> str:
            raw = fh.read(4)
            n = struct.unpack("<i", raw)[0] if len(raw) == 4 else -1
            if not 0 < n < 256:
                raise InvalidDataError(f"{path} is not a SIGPROC filterbank file.")
            return fh.read(n).decode("ascii", "replace")

        if text() != "HEADER_START":
            raise InvalidDataError(f"{path} is not a SIGPROC filterbank file.")
        while (k := text()) != "HEADER_END":
            if k in _INT:
                h[k] = struct.unpack("<i", fh.read(4))[0]
            elif k in _DBL:
                h[k] = struct.unpack("<d", fh.read(8))[0]
            elif k in _STR:
                h[k] = text()
            elif k == "signed":
                h[k] = struct.unpack("<b", fh.read(1))[0]
            else:
                raise InvalidDataError(f"{path}: unknown header keyword {k!r}.")
        off = fh.tell()
    nc, nb, nif = h["nchans"], h["nbits"], h.get("nifs", 1)
    if nif != 1:
        raise InvalidDataError("Only total-intensity files (nifs = 1) are supported.")
    spec = nc * nb // 8
    if nc * nb % 8:
        raise InvalidDataError(f"{nc} channels of {nb} bits do not fill whole bytes.")
    total = (path.stat().st_size - off) // spec
    n = total - start if count is None else min(count, total - start)
    if start < 0 or n <= 0:
        raise InvalidDataError(f"The file has {total} samples; cannot read from sample {start}.")
    if nb <= 8:
        raw = np.fromfile(path, np.uint8, n * spec, offset=off + start * spec)
        d = unpack(raw, nb)
        if nb == 8 and h.get("signed"):
            d = d.view(np.int8)
    else:
        d = np.fromfile(path, {16: "<u2", 32: "<f4"}[nb], n * nc, offset=off + start * spec)
    f = h["fch1"] + h["foff"] * np.arange(nc)
    return Filterbank(d.reshape(n, nc).T, f, h["tsamp"], h.get("tstart", 0.0) + start * h["tsamp"] / 86400, {**h, "n_samples_file": int(total), "synthetic": h.get("source_name", "").startswith("SYNTHETIC")})


def write_sigproc(path: str | Path, fb: Filterbank, nbits: int = 8) -> Path:
    """Write an 8 or 32-bit file. Data for 8 bits must already lie in 0-255."""
    if nbits not in (8, 32):
        raise InvalidDataError("Only 8 and 32-bit output is supported.")
    d = fb.data
    if nbits == 8 and (np.nanmin(d) < 0 or np.nanmax(d) > 255):
        raise InvalidDataError("The data do not fit in 8 bits; rescale them or write 32 bits.")

    def s(x: str) -> bytes:
        return struct.pack("<i", len(x)) + x.encode("ascii")

    name = str(fb.header.get("source_name", "unknown"))
    if fb.synthetic and not name.startswith("SYNTHETIC"):
        name = "SYNTHETIC_" + name
    with open(path, "wb") as fh:
        fh.write(s("HEADER_START") + s("source_name") + s(name))
        for k, v in (("telescope_id", 0), ("machine_id", 0), ("data_type", 1), ("nchans", len(fb.freq)), ("nbits", nbits), ("nifs", 1)):
            fh.write(s(k) + struct.pack("<i", v))
        for k, v in (("fch1", fb.freq[0]), ("foff", fb.freq[1] - fb.freq[0]), ("tstart", fb.tstart_mjd), ("tsamp", fb.tsamp)):
            fh.write(s(k) + struct.pack("<d", v))
        fh.write(s("HEADER_END"))
        (np.rint(d) if nbits == 8 else d).T.astype(np.uint8 if nbits == 8 else "<f4").tofile(fh)
    return Path(path)


def read_psrfits(path: str | Path, first_subint: int = 0, n_subint: int | None = None) -> Filterbank:
    """Read search-mode PSRFITS (1, 2, 4 or 8 bits) and apply the stored scales, offsets and weights.

    The first polarisation is returned when it is total intensity; two polarisations (AA+BB) are summed.
    """
    with fits.open(path, memmap=True) as hd:
        p, s = hd[0].header, hd["SUBINT"]
        h = s.header
        if str(p.get("OBS_MODE", "")).strip().upper() not in ("SEARCH", "SRCH"):
            raise InvalidDataError(f"{path} is not in search mode (OBS_MODE = {p.get('OBS_MODE')!r}).")
        nb, nc, npol, ns = int(h["NBITS"]), int(h["NCHAN"]), int(h["NPOL"]), int(h["NSBLK"])
        order = str(h.get("POL_TYPE", "AA+BB")).strip().upper()
        t = s.data[first_subint:None if n_subint is None else first_subint + n_subint]
        if len(t) == 0:
            raise InvalidDataError("No sub-integrations in that range.")
        out = []
        for r in t:
            d = unpack(np.asarray(r["DATA"], np.uint8).ravel(), nb, big_endian_bits=True)
            d = d[:ns * npol * nc].reshape(ns, npol, nc).astype(np.float32)
            scl, offs = (np.asarray(r[k], np.float32).reshape(npol, nc) if k in t.names else np.full((npol, nc), v, np.float32) for k, v in (("DAT_SCL", 1), ("DAT_OFFS", 0)))
            d = (d - float(h.get("ZERO_OFF", 0) or 0)) * scl + offs
            d = d[:, 0] + d[:, 1] if npol >= 2 and order.startswith(("AABB", "AA+BB,", "XXYY", "LLRR")) else d[:, 0]
            out.append(d * (np.asarray(r["DAT_WTS"], np.float32) if "DAT_WTS" in t.names else 1))
        f = np.asarray(t["DAT_FREQ"][0], float)
        start = float(p.get("STT_IMJD", 0)) + (float(p.get("STT_SMJD", 0)) + float(p.get("STT_OFFS", 0))) / 86400 + first_subint * ns * float(h["TBIN"]) / 86400
        return Filterbank(np.concatenate(out).T, f, float(h["TBIN"]), start, {"source_name": str(p.get("SRC_NAME", "")), "nbits": nb, "telescope": str(p.get("TELESCOP", "")), "n_subint_file": int(h["NAXIS2"])})
