"""Exception hierarchy.

Every error raised on purpose by ACHIRD derives from :class:`AchirdError`, so a
caller can catch ACHIRD failures without hiding unrelated bugs. The CLI maps
these classes to exit codes (see :mod:`achird.cli`).
"""

from __future__ import annotations


class AchirdError(Exception):
    """Base class for deliberate ACHIRD failures."""


class InvalidDataError(AchirdError, ValueError):
    """The input is malformed, inconsistent, or lacks a required array."""


class UnsupportedProductError(AchirdError, ValueError):
    """The file opened, but ACHIRD does not analyse that product type."""


class AdapterNotFoundError(AchirdError, LookupError):
    """No registered observatory adapter recognised the input."""


class OptionalDependencyError(AchirdError, ImportError):
    """A feature needs an optional package that is not installed."""

    def __init__(self, package: str, extra: str | None = None, purpose: str = "") -> None:
        hint = f' Install it with: pip install "achird[{extra}]"' if extra else ""
        what = f" for {purpose}" if purpose else ""
        super().__init__(f"The optional package '{package}' is required{what}.{hint}")
        self.package = package
        self.extra = extra


class ArchiveError(AchirdError, RuntimeError):
    """An archive query or download failed. Nothing is fabricated in its place."""


class IntegrityError(AchirdError, RuntimeError):
    """A checksum or size check failed, or an input changed while being read."""


class CandidateStateError(AchirdError, ValueError):
    """A candidate status transition or classification is not permitted."""


class ScientificGuardError(AchirdError, ValueError):
    """An operation would make an unsupported scientific claim.

    Raised, for example, when a caller asks for a ``CONFIRMED_DISCOVERY``
    classification without the required independent verification.
    """
