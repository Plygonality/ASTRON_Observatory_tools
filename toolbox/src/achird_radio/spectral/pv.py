"""Position-velocity slices."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits

from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import RadioImage
from achird_radio.spectral.cube import _cube, velocity


@dataclass
class PVSlice:
    data: np.ndarray  # (channel, offset)
    offset: np.ndarray  # arcsec along the path
    velocity: np.ndarray  # km/s
    unit: str
    width_arcsec: float
    synthetic: bool = False

    def write(self, path: str | Path) -> Path:
        h = fits.Header()
        h["CTYPE1"], h["CUNIT1"], h["CRPIX1"], h["CRVAL1"], h["CDELT1"] = "OFFSET", "arcsec", 1.0, float(self.offset[0]), float(self.offset[1] - self.offset[0])
        h["CTYPE2"], h["CUNIT2"], h["CRPIX2"], h["CRVAL2"], h["CDELT2"] = "VELO", "km/s", 1.0, float(self.velocity[0]), float(self.velocity[1] - self.velocity[0])
        h["BUNIT"], h["PVWIDTH"], h["SYNTHET"] = self.unit, (self.width_arcsec, "averaging width, arcsec"), self.synthetic
        fits.PrimaryHDU(self.data.astype(np.float32), h).writeto(path, overwrite=True)
        return Path(path)


def path_from_center(center: SkyCoord, pa_deg: float, length_arcsec: float) -> list[SkyCoord]:
    """End points of a slice through a position. Offsets grow in the direction of the position angle."""
    from astropy import units as u

    return [center.directional_offset_by((pa_deg + 180) * u.deg, length_arcsec / 2 * u.arcsec), center.directional_offset_by(pa_deg * u.deg, length_arcsec / 2 * u.arcsec)]


def pv_slice(cube: RadioImage, path: Sequence[SkyCoord], width_arcsec: float = 0.0, rest_hz: float = U.HI_REST_HZ, step_arcsec: float | None = None) -> PVSlice:
    """Slice along a path of two or more positions, averaged over ``width_arcsec`` across it. Bilinear interpolation; blank pixels are left out of the average."""
    from scipy.ndimage import map_coordinates

    c = _cube(cube)
    if len(path) < 2:
        raise InvalidDataError("A slice needs at least two positions.")
    xy = np.array([[float(v) for v in c.wcs.world_to_pixel(p)] for p in path])
    scale = np.sqrt(c.pixel_area)
    step = (step_arcsec or scale) / scale
    seg = np.diff(xy, axis=0)
    length = np.hypot(*seg.T)
    if np.any(length == 0):
        raise InvalidDataError("Two consecutive positions are the same.")
    edge = np.r_[0, np.cumsum(length)]
    s = np.arange(0, edge[-1] + 1e-9, step)
    k = np.clip(np.searchsorted(edge, s, side="right") - 1, 0, len(seg) - 1)
    t = seg[k] / length[k, None]
    p = xy[k] + (s - edge[k])[:, None] * t
    nw = max(1, int(round(width_arcsec / scale / 0.5)) + 1) if width_arcsec > 0 else 1
    w = np.linspace(-width_arcsec / scale / 2, width_arcsec / scale / 2, nw) if nw > 1 else np.zeros(1)
    x = p[:, 0][:, None] - w * t[:, 1][:, None]
    y = p[:, 1][:, None] + w * t[:, 0][:, None]
    out = np.empty((c.data.shape[0], len(s)))
    for i in range(len(out)):
        d = np.asarray(c.data[i], float)
        ok = np.isfinite(d)
        num = map_coordinates(np.where(ok, d, 0), [y, x], order=1, cval=0.0)
        den = map_coordinates(ok.astype(float), [y, x], order=1, cval=0.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            out[i] = np.where(den.sum(1) > 0.5 * nw, num.sum(1) / den.sum(1), np.nan)
    return PVSlice(out, s * scale, velocity(c, rest_hz), c.unit, width_arcsec, c.synthetic)
