"""Exceptions. They extend the :mod:`astron` hierarchy, so ``except AstronError`` catches everything raised on purpose."""

from __future__ import annotations

import platform
import sys

from astron.core.errors import (
    ArchiveError,
    AstronError,
    IntegrityError,
    InvalidDataError,
    UnsupportedProductError,
)

__all__ = ["ArchiveError", "AstronError", "AuthenticationRequired", "ConvergenceError", "ExternalToolError",
           "IntegrityError", "InvalidDataError", "MissingDependency", "UnsupportedProductError", "need"]


class AuthenticationRequired(ArchiveError):
    """The archive needs credentials that were not supplied, or refused the ones it was given."""


class ConvergenceError(AstronError, RuntimeError):
    """An iterative solver did not converge and the caller asked for that to be an error."""


class ExternalToolError(AstronError, RuntimeError):
    """An external program (WSClean, DP3, AOFlagger, ...) is missing or failed."""


def container_only(package: str) -> bool:
    """True for a package that PyPI does not offer for this system, so that it needs the container."""
    linux = sys.platform == "linux" and platform.machine() == "x86_64"
    return (package == "casacore" and not linux) or (package == "bdsf" and sys.platform == "win32")


class MissingDependency(AstronError, ImportError):
    """An optional Python package is needed for this feature."""

    def __init__(self, package: str, extra: str | None = None, purpose: str = "") -> None:
        what = f" for {purpose}" if purpose else ""
        hint = f' Install it with: pip install "astron-public-data-toolbox[{extra}]"' if extra else ""
        if container_only(package):
            hint = " It cannot be installed on this system. Run the same command in the container: apdt container ... (see the README)."
        elif package in ("casatools", "casatasks") and sys.platform == "win32":
            hint = " CASA has no Windows version; use it under Linux."
        super().__init__(f"The optional package '{package}' is required{what}.{hint}")
        self.package = package


def need(module: str, extra: str | None = None, purpose: str = ""):
    """Import an optional module, or raise :class:`MissingDependency` naming the extra that provides it."""
    import importlib

    try:
        return importlib.import_module(module)
    except ImportError as exc:
        raise MissingDependency(module.split(".")[0], extra, purpose) from exc
