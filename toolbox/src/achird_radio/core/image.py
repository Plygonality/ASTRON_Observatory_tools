"""Radio images and cubes: FITS input and output with beam, frequency and unit handling.

:class:`RadioImage` holds an image as ``(y, x)`` or a cube as ``(chan, y, x)``, whatever degenerate Stokes and
frequency axes the file has. Files are memory-mapped, so opening a cube does not read it.
"""

from __future__ import annotations

import warnings
from collections.abc import Iterable
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np
from achird.core.provenance import utc_now
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning

from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError


@dataclass(frozen=True)
class Beam:
    """Gaussian beam: FWHM axes in arcsec and position angle in degrees, north through east."""

    maj: float
    min: float
    pa: float = 0.0

    def __post_init__(self) -> None:
        if not (self.maj >= self.min > 0):
            raise InvalidDataError(f"A beam needs maj >= min > 0, not {self.maj} x {self.min} arcsec.")

    @property
    def sr(self) -> float:
        return float(U.beam_solid_angle(self.maj, self.min))

    def covariance(self) -> np.ndarray:
        """Covariance matrix (arcsec²) in (east, north) coordinates."""
        p = np.radians(self.pa)
        R = np.array([[np.sin(p), np.cos(p)], [np.cos(p), -np.sin(p)]])  # columns: major axis, minor axis
        return R @ np.diag([(self.maj * U.FWHM_TO_SIGMA) ** 2, (self.min * U.FWHM_TO_SIGMA) ** 2]) @ R.T

    @classmethod
    def from_covariance(cls, c: np.ndarray) -> Beam:
        val, vec = np.linalg.eigh(np.asarray(c, float))
        if val[0] <= 0:
            raise InvalidDataError("The covariance matrix is not positive definite, so it is not a beam.")
        e, n = vec[:, 1]
        maj, mnr = np.sqrt(val[::-1]) / U.FWHM_TO_SIGMA
        return cls(float(max(maj, mnr)), float(mnr), float(np.degrees(np.arctan2(e, n)) % 180.0))

    def deconvolve(self, other: Beam) -> Beam | None:
        """The Gaussian that, convolved with ``other``, gives this one; ``None`` if there is none."""
        c = self.covariance() - other.covariance()
        return Beam.from_covariance(c) if np.linalg.eigvalsh(c)[0] > 1e-9 * other.min**2 else None


@dataclass
class RadioImage:
    data: np.ndarray  # (y, x) or (chan, y, x)
    wcs: WCS  # celestial, two axes
    header: fits.Header
    beam: Beam | None = None
    freq: np.ndarray | None = None  # Hz, one value per channel (length 1 for an image)
    unit: str = "Jy/beam"
    stokes: str = "I"
    path: Path | None = None
    beams: list[Beam | None] | None = None  # one per channel, when the file has a beam table
    meta: dict[str, Any] = field(default_factory=dict)

    @property
    def is_cube(self) -> bool:
        return self.data.ndim == 3

    @property
    def pixel_scale(self) -> tuple[float, float]:
        """(x, y) pixel size in arcsec."""
        m = self.wcs.pixel_scale_matrix
        return float(np.hypot(*m[:, 0]) * 3600), float(np.hypot(*m[:, 1]) * 3600)

    @property
    def pixel_area(self) -> float:
        return float(abs(np.linalg.det(self.wcs.pixel_scale_matrix)) * 3600**2)

    @property
    def pixels_per_beam(self) -> float:
        return float(U.pixels_per_beam(self.require_beam().maj, self.require_beam().min, self.pixel_area))

    @property
    def synthetic(self) -> bool:
        return bool(self.header.get("SYNTHET", False))

    def require_beam(self) -> Beam:
        if self.beam is None:
            raise InvalidDataError(f"{self.path or 'image'} has no restoring beam (BMAJ/BMIN/BPA, a beam table or a CLEAN "
                                   "history record). Set RadioImage.beam explicitly.")
        return self.beam

    def require_freq(self) -> float:
        if self.freq is None or not np.isfinite(self.freq).all():
            raise InvalidDataError(f"{self.path or 'image'} has no reference frequency. Set RadioImage.freq explicitly.")
        return float(np.mean(self.freq))

    def replace(self, **kw: Any) -> RadioImage:
        return replace(self, **kw)

    def write(self, path: str | Path, history: str | None = None, overwrite: bool = True) -> Path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        h = self.wcs.to_header()
        for k in ("OBJECT", "TELESCOP", "INSTRUME", "DATE-OBS", "OBSERVER", "SYNTHET", "RESTFRQ", "SPECSYS"):
            if k in self.header and k not in h:
                h[k] = (self.header[k], self.header.comments[k])
        data = np.asarray(self.data, dtype=np.float32)
        if self.freq is not None:
            f = np.asarray(self.freq, float)
            h["CTYPE3"], h["CRPIX3"], h["CRVAL3"], h["CUNIT3"] = "FREQ", 1.0, float(f[0]), "Hz"
            h["CDELT3"] = float((f[-1] - f[0]) / (len(f) - 1)) if len(f) > 1 else float(self.meta.get("bandwidth", 1.0))
            if len(f) > 2 and np.max(np.abs(f - (f[0] + h["CDELT3"] * np.arange(len(f))))) > 1e-3 * abs(h["CDELT3"]):
                raise InvalidDataError("The channels are not evenly spaced, so a FITS linear frequency axis cannot describe them.")
            data = data if self.is_cube else data[None]
        if self.beam is not None:
            h["BMAJ"], h["BMIN"], h["BPA"] = self.beam.maj / 3600, self.beam.min / 3600, self.beam.pa
        h["BUNIT"] = self.unit
        h["DATE"] = utc_now().rstrip("Z")
        h["ORIGIN"] = "achird-radio"
        if history:
            h.add_history(history.replace("±", "+/-").replace("²", "2").encode("ascii", "replace").decode())  # FITS headers are ASCII
        hdus = fits.HDUList([fits.PrimaryHDU(data, h)])
        if self.beams and any(b != self.beam for b in self.beams):  # CASA's table of beams per channel
            b = np.array([(x.maj, x.min, x.pa) if x else (0.0, 0.0, 0.0) for x in self.beams])
            hdus[0].header["CASAMBM"] = (True, "the BEAMS table has one beam per channel")
            hdus.append(fits.BinTableHDU.from_columns([fits.Column("BMAJ", "E", "arcsec", array=b[:, 0]), fits.Column("BMIN", "E", "arcsec", array=b[:, 1]), fits.Column("BPA", "E", "deg", array=b[:, 2]),
                                                       fits.Column("CHAN", "J", array=np.arange(len(b))), fits.Column("POL", "J", array=np.zeros(len(b), int))], name="BEAMS"))
        hdus.writeto(path, overwrite=overwrite)
        return path


def _header_beam(h: fits.Header) -> Beam | None:
    if h.get("BMAJ", 0) and h.get("BMIN", 0):
        a, b = float(h["BMAJ"]) * 3600, float(h["BMIN"]) * 3600
        return Beam(max(a, b), min(a, b), float(h.get("BPA", 0.0)))
    for line in reversed(list(h.get("HISTORY", []))):  # AIPS writes the beam into HISTORY
        t = str(line).replace("=", " ").split()
        if "BMAJ" in t and "BMIN" in t:
            try:
                return Beam(float(t[t.index("BMAJ") + 1]) * 3600, float(t[t.index("BMIN") + 1]) * 3600,
                            float(t[t.index("BPA") + 1]) if "BPA" in t else 0.0)
            except (ValueError, IndexError, InvalidDataError):
                continue
    return None


def _beam_table(hdul: fits.HDUList) -> list[Beam | None] | None:
    for hdu in hdul[1:]:
        if hdu.name == "BEAMS":  # CASA's per-channel beams
            t = hdu.data
            to = {"arcsec": 1.0, "deg": 3600.0}.get(str(hdu.columns["BMAJ"].unit or "arcsec").strip().lower())
            if to is None:
                raise InvalidDataError(f"Unknown beam unit {hdu.columns['BMAJ'].unit!r} in the BEAMS table.")
            return [Beam(float(r["BMAJ"]) * to, float(r["BMIN"]) * to, float(r["BPA"])) if r["BMIN"] > 0 else None for r in t]
    return None


def _spectral_axis(h: fits.Header, w: WCS, n: int) -> np.ndarray | None:
    if w.wcs.spec < 0:
        for key in ("RESTFRQ", "RESTFREQ", "FREQ", "CRVAL3", "OBSFREQ"):  # a two-dimensional image with a frequency keyword
            v = h.get(key)
            if v and 1e6 < float(v) < 1e13 and (key != "CRVAL3" or str(h.get("CTYPE3", "")).startswith("FREQ")):
                return np.array([float(v)])
        return None
    s = w.sub([w.wcs.spec + 1])
    ctype = s.wcs.ctype[0][:4]
    vals = s.wcs_pix2world(np.arange(n)[:, None], 0)[:, 0]
    if ctype == "FREQ":
        return vals
    rest = float(h.get("RESTFRQ", h.get("RESTFREQ", 0)) or 0)
    if ctype in ("VRAD", "VELO", "VOPT", "FELO") and rest > 0:
        x = vals / U.C
        return rest * (1 - x) if ctype in ("VRAD", "VELO") else rest / (1 + x)
    if ctype == "WAVE":
        return U.C / vals
    return None


def read_image(path: str | Path, stokes: int | str = 0, hdu: int | None = None, memmap: bool = True) -> RadioImage:
    """Open a FITS image or cube. ``stokes`` picks one plane by index, or by name such as ``"Q"``."""
    path = Path(path)
    hdul = fits.open(path, memmap=memmap)
    idx = hdu if hdu is not None else next((i for i, x in enumerate(hdul) if x.header.get("NAXIS", 0) >= 2 and
                                            getattr(x, "is_image", False)), None)
    if idx is None:
        raise InvalidDataError(f"{path} has no image extension.")
    h = hdul[idx].header
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)  # notes on harmless repairs, dozens per ALMA file
        w = WCS(h)
    if not w.has_celestial:
        raise InvalidDataError(f"{path} has no celestial coordinate system.")
    data = hdul[idx].data
    # Reduce the data to (y, x) or (chan, y, x). FITS axis i is NumPy axis naxis-1-i.
    names = ["celestial" if i in (w.wcs.lng, w.wcs.lat) else "spectral" if i == w.wcs.spec else
             "stokes" if w.wcs.ctype[i].strip() == "STOKES" else "other" for i in range(w.naxis)]
    order = [names[data.ndim - 1 - k] if data.ndim - 1 - k < len(names) else "other" for k in range(data.ndim)]
    label = "I"
    index: list[Any] = []
    for k, name in enumerate(order):
        if name in ("celestial", "spectral"):
            index.append(slice(None))
        elif name == "stokes":
            i = [n for n in range(len(names)) if names[n] == "stokes"][0]
            codes = [int(round(w.wcs.crval[i] + (j + 1 - w.wcs.crpix[i]) * w.wcs.cdelt[i])) for j in range(data.shape[k])]
            labels = [{1: "I", 2: "Q", 3: "U", 4: "V"}.get(c, f"code{c}") for c in codes]
            if isinstance(stokes, str):
                if stokes not in labels:
                    raise InvalidDataError(f"{path} has Stokes {labels}, not {stokes}.")
                j = labels.index(stokes)
            else:
                j = stokes
            label = labels[j]
            index.append(j)
        else:
            if data.shape[k] != 1:
                raise InvalidDataError(f"{path}: cannot interpret axis {k} of length {data.shape[k]} ({w.wcs.ctype}).")
            index.append(0)
    data = data[tuple(index)]
    if w.wcs.lng > w.wcs.lat:
        raise InvalidDataError(f"{path}: the latitude axis comes before the longitude axis, which is not supported.")
    if data.ndim == 3 and order.index("spectral") > order.index("celestial"):
        data = np.moveaxis(data, -1, 0)
    freq = _spectral_axis(h, w, data.shape[0] if data.ndim == 3 else 1)
    if data.ndim == 3 and data.shape[0] == 1:
        data = data[0]
    beams = _beam_table(hdul)
    beam = _header_beam(h)
    if beam is None and beams:
        ok = [b for b in beams if b]
        beam = max(ok, key=lambda b: b.maj * b.min) if ok else None
    return RadioImage(data, w.celestial, h, beam, freq, str(h.get("BUNIT", "")).strip() or "unknown", label, path, beams)


def make_wcs(ra: float, dec: float, npix: int | tuple[int, int], cell_arcsec: float, projection: str = "SIN") -> WCS:
    """Tangent-point WCS with north up and east left. The reference pixel is ``npix // 2 + 1``, as WSClean uses."""
    nx, ny = (npix, npix) if np.isscalar(npix) else npix
    w = WCS(naxis=2)
    w.wcs.ctype = [f"RA---{projection}", f"DEC--{projection}"]
    w.wcs.crval = [ra, dec]
    w.wcs.crpix = [nx // 2 + 1, ny // 2 + 1]
    w.wcs.cdelt = [-cell_arcsec / 3600, cell_arcsec / 3600]
    w.wcs.cunit = ["deg", "deg"]
    w.wcs.radesys = "ICRS"
    w.array_shape = (ny, nx)
    return w


def gaussian_kernel(cov_arcsec2: np.ndarray, wcs: WCS, truncate: float = 5.0) -> np.ndarray:
    """Unit-peak Gaussian on the pixel grid, for a covariance in (east, north) arcsec²."""
    m = wcs.pixel_scale_matrix * 3600  # pixel offsets -> (east, north) arcsec
    inv = np.linalg.inv(cov_arcsec2)
    sig = np.sqrt(np.linalg.eigvalsh(cov_arcsec2)[-1])
    scale = np.sqrt(abs(np.linalg.det(m)))
    h = max(1, int(np.ceil(truncate * sig / scale)))
    y, x = np.mgrid[-h:h + 1, -h:h + 1]
    e, n = m[0, 0] * x + m[0, 1] * y, m[1, 0] * x + m[1, 1] * y
    return np.exp(-0.5 * (inv[0, 0] * e * e + 2 * inv[0, 1] * e * n + inv[1, 1] * n * n))


def convolve_to_beam(img: RadioImage, target: Beam) -> RadioImage:
    """Convolve an image to a larger beam. The result stays in Jy/beam of the new beam.

    The kernel is applied as its analytic Fourier transform. A kernel sampled on the pixel grid is wrong when it is narrower than a pixel, which
    happens when the new beam is only slightly larger than the old one: that left errors of 3 % in the peak.
    """
    from scipy.fft import irfft2, next_fast_len, rfft2

    have = img.require_beam()
    if img.is_cube:
        raise InvalidDataError("convolve_to_beam works on one plane; use achird_radio.spectral.cube.to_common_beam for cubes.")
    if np.allclose(target.covariance(), have.covariance(), rtol=1e-6, atol=1e-6 * target.min**2):
        return img.replace(beam=target)
    kernel_beam = target.deconvolve(have)
    if kernel_beam is None:
        raise InvalidDataError(f"The target beam {target} does not contain the image beam {have}.")
    minv = np.linalg.inv(img.wcs.pixel_scale_matrix * 3600)
    cov = minv @ kernel_beam.covariance() @ minv.T  # pixels², in (x, y)
    data = np.asarray(img.data, float)
    pad = int(np.ceil(5 * np.sqrt(np.linalg.eigvalsh(cov)[-1]))) + 1  # keeps the two edges from wrapping onto each other
    shape = [next_fast_len(n + pad, real=True) for n in data.shape]
    fy, fx = np.fft.fftfreq(shape[0])[:, None], np.fft.rfftfreq(shape[1])[None, :]
    k = np.exp(-2 * np.pi**2 * (cov[0, 0] * fx**2 + 2 * cov[0, 1] * fx * fy + cov[1, 1] * fy**2))

    def smooth(a: np.ndarray) -> np.ndarray:
        return irfft2(rfft2(a, shape) * k, shape)[:a.shape[0], :a.shape[1]]

    bad = ~np.isfinite(data)
    out = smooth(np.where(bad, 0.0, data)) * (target.sr / have.sr if "beam" in img.unit.lower() else 1.0)
    if bad.any():
        weight = smooth((~bad).astype(float))
        out = out / np.where(weight > 0.5, weight, np.nan)
        out[bad] = np.nan
    return img.replace(data=out, beam=target)


def common_beam(beams: list[Beam]) -> Beam:
    """Smallest beam all given beams can be convolved to (radio-beam's algorithm), padded by 0.1 % for round-off."""
    from astropy import units as u
    from radio_beam import Beams

    uniq = list(dict.fromkeys(beams))
    if len(uniq) == 1:
        return uniq[0]
    c = Beams(major=[b.maj for b in uniq] * u.arcsec, minor=[b.min for b in uniq] * u.arcsec,
              pa=[b.pa for b in uniq] * u.deg).common_beam()
    pad = 1.001
    out = Beam(float(c.major.to_value(u.arcsec)) * pad, float(c.minor.to_value(u.arcsec)) * pad, float(c.pa.to_value(u.deg)))
    for b in uniq:
        if out.deconvolve(b) is None:
            raise InvalidDataError(f"The common beam {out} does not contain {b}.")
    return out


def write_planes(path: str | Path, like: RadioImage, planes: Iterable[np.ndarray], history: str | None = None) -> Path:
    """Write a cube channel by channel, so that a cube larger than memory can be made. ``like`` supplies the header, the shape and the frequencies."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    n, ny, nx = like.data.shape
    if like.beams and any(b != like.beam for b in like.beams):
        raise InvalidDataError("The channels have different beams; use to_common_beam first.")
    tmp = path.with_name(path.name + ".part")
    small = like.replace(data=np.zeros((n, 1, 1), np.float32))
    head = path.with_name(path.name + ".head")
    small.write(head, history)
    h = fits.getheader(head)
    head.unlink()
    h["NAXIS1"], h["NAXIS2"], h["BITPIX"] = nx, ny, -32
    done = 0
    if tmp.exists():
        tmp.unlink()
    out = fits.StreamingHDU(tmp, h)
    try:
        for p in planes:
            if p.shape != (ny, nx):
                raise InvalidDataError(f"plane {done} has shape {p.shape}, expected {(ny, nx)}.")
            out.write(np.asarray(p, ">f4"))
            done += 1
    finally:
        out.close()
    if done != n:
        tmp.unlink()
        raise InvalidDataError(f"{done} planes were given for a cube of {n} channels.")
    tmp.replace(path)
    return path
