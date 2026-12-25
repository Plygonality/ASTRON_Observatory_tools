"""Radio unit conversions with the conventions written down.

* Spectral index: ``S ∝ ν^α``, so optically thin synchrotron emission has α ≈ -0.7.
* Beam solid angle: ``Ω = π θ_maj θ_min / (4 ln 2)``.
* Brightness temperature: Rayleigh-Jeans, ``T = c² S / (2 k ν² Ω)``.
* Radio velocity: ``v = c (1 - ν/ν0)``. Optical velocity: ``v = c (ν0/ν - 1)``.
"""

from __future__ import annotations

import numpy as np

C = 299_792_458.0  # m/s, exact
K_B = 1.380649e-23  # J/K, exact
JY = 1e-26  # W m^-2 Hz^-1
ARCSEC = np.pi / 648_000.0  # rad
FWHM_TO_SIGMA = 1.0 / np.sqrt(8.0 * np.log(2.0))
HI_REST_HZ = 1_420_405_751.768  # HI 21 cm


def beam_solid_angle(bmaj_arcsec, bmin_arcsec):
    """Solid angle of a Gaussian beam in steradian, from FWHM axes in arcsec."""
    return np.pi / (4 * np.log(2)) * np.asarray(bmaj_arcsec) * np.asarray(bmin_arcsec) * ARCSEC**2


def pixels_per_beam(bmaj_arcsec, bmin_arcsec, pixel_area_arcsec2):
    return np.pi / (4 * np.log(2)) * np.asarray(bmaj_arcsec) * np.asarray(bmin_arcsec) / pixel_area_arcsec2


def jybeam_to_kelvin(s_jybeam, freq_hz, bmaj_arcsec, bmin_arcsec):
    return np.asarray(s_jybeam) * JY * C**2 / (2 * K_B * np.asarray(freq_hz) ** 2 * beam_solid_angle(bmaj_arcsec, bmin_arcsec))


def kelvin_to_jybeam(t_k, freq_hz, bmaj_arcsec, bmin_arcsec):
    return np.asarray(t_k) * 2 * K_B * np.asarray(freq_hz) ** 2 * beam_solid_angle(bmaj_arcsec, bmin_arcsec) / (JY * C**2)


def scale_flux(s, freq_from, freq_to, alpha):
    """Scale a flux density between frequencies: ``S ∝ ν^alpha``."""
    return np.asarray(s) * (np.asarray(freq_to) / np.asarray(freq_from)) ** alpha


def freq_to_velocity(freq_hz, rest_hz, convention: str = "radio"):
    """Velocity in m/s. The frame is that of the input frequencies; no frame correction is applied."""
    x = np.asarray(freq_hz) / rest_hz
    if convention == "radio":
        return C * (1 - x)
    if convention == "optical":
        return C * (1 / x - 1)
    if convention == "relativistic":
        return C * (1 - x**2) / (1 + x**2)
    raise ValueError("convention must be 'radio', 'optical' or 'relativistic'")


def lambda_squared(freq_hz):
    return (C / np.asarray(freq_hz)) ** 2
