"""Masses and column densities from line fluxes."""

from __future__ import annotations

import numpy as np

from achird_radio.core import units as U
from achird_radio.core.errors import InvalidDataError

A10 = 2.86888e-15  # s^-1, spontaneous emission rate of the 21 cm line
_H, _MH, _MSUN, _MPC = 6.62607015e-34, 1.6735575e-27, 1.98841e30, 3.0856775814913673e22


def hi_mass(flux_jy_hz, d_l_mpc):
    """HI mass in solar masses from ``∫S dν`` (Jy Hz, observed frame) and the luminosity distance: 49.7 D_L² S, for optically thin gas.

    With frequencies there is no redshift factor to forget (Meyer et al. 2017, PASA 34, 52). See :func:`hi_mass_velocity` for Jy km/s.
    """
    return 16 * np.pi * _MH / (3 * _H * U.HI_REST_HZ * A10) * (np.asarray(d_l_mpc) * _MPC) ** 2 * np.asarray(flux_jy_hz) * U.JY / _MSUN


def hi_mass_velocity(flux_jy_kms, d_l_mpc, z=0.0):
    """HI mass from ``∫S dv`` in Jy km/s with ``dv = c dν/ν_rest × (1+z)²``, i.e. optical-velocity widths c·Δz: ``2.36e5 D_L² S / (1+z)²``."""
    return hi_mass(np.asarray(flux_jy_kms) * 1e3 * U.HI_REST_HZ / U.C / (1 + np.asarray(z)) ** 2, d_l_mpc)


def hi_column_density(m0_jybeam_kms, beam, z=0.0):
    """Column density (cm⁻²) from a moment-0 map in Jy/beam km/s: ``1.10e24 (1+z)² S/(θmaj θmin)`` with widths c·Δz. Optically thin gas."""
    t = U.jybeam_to_kelvin(1.0, U.HI_REST_HZ, beam.maj, beam.min)
    return 1.823e18 * t * np.asarray(m0_jybeam_kms) * (1 + z) ** 2


def line_luminosity(flux_jy_kms, nu_obs_ghz, d_l_mpc, z):
    """L' in K km/s pc²: ``3.25e7 S Δv ν_obs⁻² D_L² (1+z)⁻³`` (Solomon & Vanden Bout 2005), used for CO."""
    return 3.25e7 * np.asarray(flux_jy_kms) * np.asarray(nu_obs_ghz) ** -2.0 * np.asarray(d_l_mpc) ** 2 * (1 + np.asarray(z)) ** -3.0


def molecular_mass(l_co_prime, alpha_co: float = 4.3, r_j1: float = 1.0):
    """Molecular gas mass. ``alpha_co`` in M☉/(K km/s pc²): 4.3 for the Milky Way including helium, about 0.8 in starbursts. This factor dominates the error."""
    if r_j1 <= 0:
        raise InvalidDataError("r_j1 must be positive.")
    return alpha_co * np.asarray(l_co_prime) / r_j1


def line_width(v: np.ndarray, s: np.ndarray, level: float = 0.5) -> tuple[float, float]:
    """Width (km/s) at a fraction of the peak and the central velocity, by linear interpolation from the outside inwards."""
    o = np.argsort(v)
    v, s = np.asarray(v, float)[o], np.nan_to_num(np.asarray(s, float)[o])
    cut = level * s.max()
    k = np.nonzero(s >= cut)[0]
    if s.max() <= 0 or k[0] == 0 or k[-1] == len(s) - 1:
        raise InvalidDataError("The line is not detected or runs off the edge of the band.")
    a = np.interp(cut, [s[k[0] - 1], s[k[0]]], [v[k[0] - 1], v[k[0]]])
    b = np.interp(cut, [s[k[-1] + 1], s[k[-1]]], [v[k[-1] + 1], v[k[-1]]])
    return float(b - a), float((a + b) / 2)
