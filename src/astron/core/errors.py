"""Exception hierarchy.

Every error raised on purpose by ASTRON derives from :class:`AstronError`, so a
caller can catch ASTRON failures without hiding unrelated bugs. The CLI maps
these classes to exit codes (see :mod:`astron.cli`).
"""

from __future__ import annotations


class AstronError(Exception):
    """Base class for deliberate ASTRON failures."""


class InvalidDataError(AstronError, ValueError):
    """The input is malformed, inconsistent, or lacks a required array."""


class UnsupportedProductError(AstronError, ValueError):
    """The file opened, but ASTRON does not analyse that product type."""


class AdapterNotFoundError(AstronError, LookupError):
    """No registered observatory adapter recognised the input."""


class OptionalDependencyError(AstronError, ImportError):
    """A feature needs an optional package that is not installed."""

    def __init__(self, package: str, extra: str | None = None, purpose: str = "") -> None:
        hint = f' Install it with: pip install "astron-research[{extra}]"' if extra else ""
        what = f" for {purpose}" if purpose else ""
        super().__init__(f"The optional package '{package}' is required{what}.{hint}")
        self.package = package
        self.extra = extra


class ArchiveError(AstronError, RuntimeError):
    """An archive query or download failed. Nothing is fabricated in its place."""


class IntegrityError(AstronError, RuntimeError):
    """A checksum or size check failed, or an input changed while being read."""


class CandidateStateError(AstronError, ValueError):
    """A candidate status transition or classification is not permitted."""


class ScientificGuardError(AstronError, ValueError):
    """An operation would make an unsupported scientific claim.

    Raised, for example, when a caller asks for a ``CONFIRMED_DISCOVERY``
    classification without the required independent verification.
    """
