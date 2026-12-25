"""Sky models: components with patches, prediction, and the BBS text format of DP3, LSMTool and WSClean."""

from __future__ import annotations

import csv
import re
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from astropy.coordinates import Angle

from achird_radio import _kernels
from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.ms import radec_to_lmn


@dataclass
class Component:
    ra: float  # deg
    dec: float  # deg
    flux: float  # Jy at ref_freq
    ref_freq: float  # Hz
    spectrum: tuple[float, ...] = (-0.7,)  # log-polynomial: log10 S = log10 S0 + c0 x + c1 x² ..., x = log10(ν/ν0)
    log_si: bool = True  # False: S = S0 + c0 y + c1 y² ..., y = ν/ν0 - 1 (WSClean's -fit-spectral-pol)
    maj: float = 0.0  # arcsec, FWHM
    min: float = 0.0
    pa: float = 0.0  # deg, north through east
    name: str = ""
    patch: str = "field"

    def flux_at(self, freq) -> np.ndarray:
        f = np.asarray(freq, float)
        if self.log_si:
            x = np.log10(f / self.ref_freq)
            return self.flux * 10 ** sum((c * x ** (i + 1) for i, c in enumerate(self.spectrum)), np.zeros_like(f))
        y = f / self.ref_freq - 1
        return self.flux + sum((c * y ** (i + 1) for i, c in enumerate(self.spectrum)), np.zeros_like(f))


@dataclass
class SkyModel:
    components: list[Component] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.components)

    @property
    def patches(self) -> list[str]:
        return list(dict.fromkeys(c.patch for c in self.components))

    def patch(self, name: str) -> SkyModel:
        return SkyModel([c for c in self.components if c.patch == name])

    def total_flux(self, freq: float) -> float:
        return float(sum(c.flux_at(freq) for c in self.components))

    def predict(self, uvw: np.ndarray, freq: np.ndarray, ra0: float, dec0: float) -> np.ndarray:
        """Stokes I visibilities ``(row, chan)``, by direct Fourier transform.

        The cost grows as rows × channels × components, about 10⁸ component-visibilities per second per core.
        For images with many components use WSClean's ``-predict``. No primary beam and no smearing are applied.
        """
        f = np.asarray(freq, float)
        c = self.components
        if not c:
            return np.zeros((len(uvw), len(f)), np.complex128)
        lmn = radec_to_lmn([x.ra for x in c], [x.dec for x in c], ra0, dec0)
        if np.any(np.hypot(lmn[:, 0], lmn[:, 1]) >= 1):
            raise InvalidDataError("A component is 90 degrees or more from the phase centre.")
        shape = np.array([[x.maj * U.ARCSEC, x.min * U.ARCSEC, np.radians(x.pa)] for x in c])
        return _kernels.dft_predict(np.asarray(uvw, float), f, lmn, np.array([x.flux_at(f) for x in c]), shape)

    def group(self, n_patches: int, ref_freq: float | None = None) -> SkyModel:
        """Assign components to patches around the brightest ones, for direction-dependent calibration."""
        if not self.components:
            return SkyModel()
        f = ref_freq or self.components[0].ref_freq
        s = np.array([float(c.flux_at(f)) for c in self.components])
        v = _unit([c.ra for c in self.components], [c.dec for c in self.components])
        # Farthest-point selection weighted by flux: bright, well-separated directions first.
        centres = [int(np.argmax(s))]
        while len(centres) < min(n_patches, len(s)):
            d = np.min([1 - v @ v[i] for i in centres], axis=0)
            centres.append(int(np.argmax(np.where(np.isin(np.arange(len(s)), centres), -1, s * d))))
        nearest = np.argmax(v @ v[centres].T, axis=1)
        return SkyModel([Component(**{**c.__dict__, "patch": f"patch_{k:02d}"}) for c, k in zip(self.components, nearest)])

    # ---- BBS / makesourcedb text format

    def write(self, path: str | Path) -> Path:
        path = Path(path)
        ref = self.components[0].ref_freq if self.components else 150e6
        lines = [f"FORMAT = Name, Type, Patch, Ra, Dec, I, SpectralIndex, LogarithmicSI, ReferenceFrequency='{ref}', "
                 "MajorAxis, MinorAxis, Orientation", ""]
        for p in self.patches:
            cs = self.patch(p).components
            w = np.array([abs(c.flux) for c in cs]) + 1e-30
            x = (_unit([c.ra for c in cs], [c.dec for c in cs]) * w[:, None]).sum(0)
            lines.append(f", , {p}, {_ra(np.degrees(np.arctan2(x[1], x[0])))}, {_dec(np.degrees(np.arctan2(x[2], np.hypot(*x[:2]))))}")
        for i, c in enumerate(self.components):
            gauss = c.maj > 0
            lines.append(f"{c.name or f's{i:05d}'}, {'GAUSSIAN' if gauss else 'POINT'}, {c.patch}, {_ra(c.ra)}, {_dec(c.dec)}, "
                         f"{c.flux:.10g}, [{','.join(f'{x:.8g}' for x in c.spectrum)}], {str(c.log_si).lower()}, {c.ref_freq:.10g}, "
                         + (f"{c.maj:.6g}, {c.min:.6g}, {c.pa:.6g}" if gauss else ", , "))
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return path

    @classmethod
    def read(cls, path: str | Path) -> SkyModel:
        """Read a BBS sky model, including the component lists that WSClean writes with ``-save-source-list``."""
        cols, defaults, out = None, {}, []
        for raw in Path(path).read_text(encoding="utf-8").splitlines():
            line = raw.strip()
            m = re.match(r"^#?\s*\(?\s*(.*?)\s*\)?\s*=\s*format\s*$", line, re.I) or re.match(r"^#?\s*format\s*=\s*(.*)$", line, re.I)
            if m:
                cols = []
                for part in _split(m[1]):
                    k, _, d = part.partition("=")
                    cols.append(k.strip().lower())
                    if d:
                        defaults[k.strip().lower()] = d.strip().strip("'\"")
                continue
            if not line or line.startswith("#"):
                continue
            if cols is None:
                raise InvalidDataError(f"{path}: no FORMAT line before the first component.")
            row = {**defaults, **{k: v.strip() for k, v in zip(cols, _split(line)) if v.strip()}}
            if not row.get("name"):
                continue  # patch definition
            q = [k for k in ("q", "u", "v") if float(row.get(k, 0) or 0) != 0]
            if q:
                raise InvalidDataError(f"{path}: component {row['name']} has polarised flux {q}; only Stokes I is supported.")
            si = [float(x) for x in row.get("spectralindex", "").strip("[]").split(",") if x.strip()]
            g = row.get("type", "POINT").upper() == "GAUSSIAN"
            out.append(Component(_parse_ra(row["ra"]), _parse_dec(row["dec"]), float(row["i"]), float(row.get("referencefrequency", 0) or 0) or 1.0,
                                 tuple(si), str(row.get("logarithmicsi", "true")).lower() != "false",
                                 float(row.get("majoraxis", 0) or 0) if g else 0.0, float(row.get("minoraxis", 0) or 0) if g else 0.0,
                                 float(row.get("orientation", 0) or 0) if g else 0.0, row["name"], row.get("patch") or "field"))
        return cls(out)

    @classmethod
    def from_catalog(cls, table, alpha: float | Sequence[float] = -0.7, min_flux_jy: float = 0.0) -> SkyModel:
        """Build a model from a catalogue that satisfies :data:`achird_radio.core.contracts.SOURCE_SCHEMA`."""
        from achird_radio.core.contracts import SOURCE_SCHEMA

        t = SOURCE_SCHEMA.validate(table)
        a = np.broadcast_to(np.asarray(alpha, float), len(t))
        out = []
        for r, al in zip(t, a):
            if not r["total_flux"] >= min_flux_jy:
                continue
            ext = "dc_maj" in t.colnames and np.isfinite(r["dc_maj"]) and r["dc_maj"] > 0
            out.append(Component(float(r["ra"]), float(r["dec"]), float(r["total_flux"]), float(r["freq"]) * 1e6,
                                 (float(al) if np.isfinite(al) else -0.7,), True, float(r["dc_maj"]) if ext else 0.0,
                                 float(r["dc_min"]) if ext else 0.0, float(r["dc_pa"]) if ext else 0.0, str(r["source_id"])))
        return cls(out)


def _split(line: str) -> list[str]:
    """Split on commas that are not inside [...] or quotes."""
    line = re.sub(r"\[[^\]]*\]", lambda m: m[0].replace(",", ";"), line)
    return [x.replace(";", ",") for x in next(csv.reader([line], quotechar="'", skipinitialspace=True))]


def _unit(ra, dec) -> np.ndarray:
    a, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)


def _ra(deg: float) -> str:
    return Angle(deg % 360, "deg").to_string(unit="hourangle", sep=":", precision=6, pad=True)


def _dec(deg: float) -> str:  # DP3 writes declinations with dots between the fields
    return Angle(deg, "deg").to_string(unit="deg", sep=".", precision=5, pad=True, alwayssign=True)


def _parse_ra(s: str) -> float:
    s = s.strip()
    if ":" in s or "h" in s:
        return float(Angle(s, "hourangle").deg) % 360
    return (float(np.degrees(float(s[:-3]))) if s.endswith("rad") else float(s.replace("deg", ""))) % 360


def _parse_dec(s: str) -> float:
    s = s.strip()
    if s.count(".") >= 2:
        sign = -1.0 if s.startswith("-") else 1.0
        d, m, sec = s.lstrip("+-").split(".", 2)
        return sign * (int(d) + int(m) / 60 + float(sec) / 3600)
    if ":" in s or "d" in s and not s.endswith("deg"):
        return float(Angle(s, "deg").deg)
    return float(np.degrees(float(s[:-3]))) if s.endswith("rad") else float(s.replace("deg", ""))
