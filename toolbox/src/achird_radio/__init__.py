"""Achird Radio, a sub tool of ACHIRD (``achird radio``).

Tools for public radio-interferometer data, first of all from ASTRON's LOFAR and Apertif/WSRT, and for
joint analysis with NASA, ESA and other multi-wavelength archives.

Subpackages are imported on demand, so ``import achird_radio`` stays fast and works without the optional packages::

    from achird_radio.data_access import tap, lofar_surveys
    from achird_radio.imaging import wsclean
    from achird_radio.source_finding import gaussfit

This project is not affiliated with or endorsed by ASTRON, the Netherlands Institute for Radio Astronomy.
"""

from __future__ import annotations

__version__ = "0.1.1"
__all__ = ["__version__"]
