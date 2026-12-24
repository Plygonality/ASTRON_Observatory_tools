"""ASTRON Public Data Toolbox (``apdt``).

Tools for public radio-interferometer data, first of all from ASTRON's LOFAR and Apertif/WSRT, and for
joint analysis with NASA, ESA and other multi-wavelength archives.

Subpackages are imported on demand, so ``import apdt`` stays fast and works without the optional packages::

    from apdt.data_access import tap, lofar_surveys
    from apdt.imaging import wsclean
    from apdt.source_finding import gaussfit

This project is not affiliated with or endorsed by ASTRON, the Netherlands Institute for Radio Astronomy.
"""

from __future__ import annotations

__version__ = "0.1.0"
__all__ = ["__version__"]
