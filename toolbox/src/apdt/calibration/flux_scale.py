"""Flux-density scales of standard calibrators.

* ``SH12``: Scaife & Heald 2012, MNRAS 423, L30, valid 30-300 MHz, ``S = A0 · 10^(Σ_{i≥1} A_i log10(ν/150 MHz)^i)``.
  This is the usual scale for LOFAR.
* ``PB17``: Perley & Butler 2017, ApJS 230, 7, valid 50 MHz-50 GHz for the sources here,
  ``log10 S = Σ_{i≥0} a_i log10(ν/1 GHz)^i``.

Provenance of the coefficients. They were entered without access to the papers. PB17 for 3C 286 and 3C 295 was then confirmed
against published copies of the table; the other PB17 rows and all of SH12 were not. The two scales agree within 10 % at
150 MHz for the five sources they share (3C 286: SH12 is 8.5 % lower, 3C 295: 9.7 % higher; the rest within 5 %), and for 3C 196 at 73.8 MHz the ratio
is within 0.5 % of a published value. Compare with the papers before relying on them for absolute fluxes.
"""

from __future__ import annotations

import numpy as np

from apdt.core.errors import InvalidDataError

SH12 = {
    "3C48": (64.768, -0.387, -0.420, 0.181),
    "3C147": (66.738, -0.022, -1.012, 0.549),
    "3C196": (83.084, -0.699, -0.110),
    "3C286": (27.477, -0.158, 0.032, -0.180),
    "3C287": (16.367, -0.364),
    "3C295": (97.763, -0.582, -0.298, 0.583, -0.363),
    "3C380": (77.352, -0.767),
}
PB17 = {
    "3C48": (1.3253, -0.7553, -0.1914, 0.0498),
    "3C147": (1.4516, -0.6961, -0.2007, 0.0640, -0.0464, 0.0289),
    "3C196": (1.2872, -0.8530, -0.1534, -0.0200, 0.0201),
    "3C286": (1.2481, -0.4507, -0.1798, 0.0357),
    "3C295": (1.4701, -0.7658, -0.2780, -0.0347, 0.0399),
}
RANGE_HZ = {"SH12": (30e6, 300e6), "PB17": (50e6, 50e9)}
# J2000 positions in degrees
POSITIONS = {
    "3C48": (24.42208, 33.15976), "3C147": (85.65057, 49.85201), "3C196": (123.40014, 48.21739),
    "3C286": (202.78453, 30.50915), "3C287": (202.65679, 25.15308), "3C295": (212.83527, 52.20264),
    "3C380": (277.38242, 48.74616),
}


def calibrator_flux(name: str, freq_hz, scale: str = "SH12", extrapolate: bool = False) -> np.ndarray:
    """Flux density in Jy. Frequencies outside the fitted range raise an error unless ``extrapolate`` is set."""
    key = name.upper().replace(" ", "")
    tab = {"SH12": SH12, "PB17": PB17}.get(scale)
    if tab is None:
        raise InvalidDataError(f"Unknown flux scale {scale!r}; use SH12 or PB17.")
    if key not in tab:
        raise InvalidDataError(f"{name} is not in {scale}; available: {sorted(tab)}.")
    f = np.asarray(freq_hz, float)
    lo, hi = RANGE_HZ[scale]
    if not extrapolate and np.any((f < lo) | (f > hi)):
        raise InvalidDataError(f"{scale} is valid from {lo / 1e6:g} to {hi / 1e6:g} MHz. Pass extrapolate=True to go outside it.")
    c = tab[key]
    if scale == "SH12":
        x = np.log10(f / 150e6)
        return c[0] * 10 ** sum(a * x**i for i, a in enumerate(c[1:], 1))
    x = np.log10(f / 1e9)
    return 10 ** sum(a * x**i for i, a in enumerate(c))


def nearest_calibrator(ra: float, dec: float, max_sep_deg: float = 1.0) -> str | None:
    """Name of the standard calibrator within ``max_sep_deg`` of a position, or ``None``."""
    r, d = np.radians(ra), np.radians(dec)
    best = min(((np.degrees(np.arccos(np.clip(np.sin(d) * np.sin(np.radians(b)) + np.cos(d) * np.cos(np.radians(b)) *
                                              np.cos(r - np.radians(a)), -1, 1))), k) for k, (a, b) in POSITIONS.items()))
    return best[1] if best[0] <= max_sep_deg else None
