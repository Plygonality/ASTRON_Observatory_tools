"""Observatory adapter interface and registry.

An adapter turns one file into one ASTRON model object (an
:class:`~astron.models.observation.Observation`, a
:class:`~astron.models.timeseries.LightCurve`, a
:class:`~astron.models.spectrum.Spectrum1D` or a
:class:`~astron.models.spectrum.SpectralCube`). It must:

1. Hash the file before reading it and confirm the hash after closing it.
2. Copy observatory-specific metadata instead of discarding it.
3. Leave missing values missing.
4. Attach the DQ dictionary that matches *this* instrument, or none.
5. Decide :class:`~astron.core.vocabulary.DataKind` conservatively. A file is
   an ``OBSERVATION`` only when ASTRON's own acquisition record (a sidecar
   written at download time whose SHA-256 matches the file) names a public
   archive. Otherwise it is ``UNVERIFIED`` (or ``SIMULATION``/``SYNTHETIC``
   when metadata says so).

To add an observatory, subclass :class:`ObservatoryAdapter`, implement
:meth:`identify` and :meth:`open`, and call :func:`register`. See
``docs/adding_an_observatory.md``.
"""

from __future__ import annotations

import json
import logging
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any

from astron.core.errors import AdapterNotFoundError
from astron.core.vocabulary import DataKind, ImplementationStatus
from astron.models.observation import Observation
from astron.models.spectrum import SpectralCube, Spectrum1D
from astron.models.timeseries import LightCurve

logger = logging.getLogger(__name__)

Dataset = Observation | LightCurve | Spectrum1D | SpectralCube

SIDECAR_SUFFIX = ".astron.json"


class ObservatoryAdapter(ABC):
    #: Registry key, e.g. ``"jwst"``.
    name: str = ""
    #: Human-readable observatory name.
    observatory: str = ""
    #: Honest implementation status (see ``docs/observatories/status.md``).
    status: ImplementationStatus = ImplementationStatus.PLANNED
    #: What the adapter reads, in one sentence.
    supported_products: str = ""
    #: Known limitations, shown by ``astron observatories``.
    limitations: tuple[str, ...] = ()
    #: Optional dependency extra needed, if any.
    requires_extra: str | None = None
    version: str = "1"

    @abstractmethod
    def identify(self, path: Path) -> float:
        """Confidence in [0, 1] that this adapter reads ``path``. Must not raise."""

    @abstractmethod
    def open(self, path: Path, **options: Any) -> Dataset:
        """Read the file into an ASTRON model object."""

    def describe(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "observatory": self.observatory,
            "status": self.status.value,
            "supported_products": self.supported_products,
            "limitations": list(self.limitations),
            "requires_extra": self.requires_extra,
        }


_REGISTRY: dict[str, ObservatoryAdapter] = {}


def register(adapter: ObservatoryAdapter) -> ObservatoryAdapter:
    if not adapter.name:
        raise ValueError("Adapter must define a name.")
    _REGISTRY[adapter.name] = adapter
    return adapter


def get_adapter(name: str) -> ObservatoryAdapter:
    _ensure_builtin()
    try:
        return _REGISTRY[name.lower()]
    except KeyError as exc:
        raise AdapterNotFoundError(
            f"No adapter named {name!r}. Available: {', '.join(sorted(_REGISTRY))}."
        ) from exc


def list_adapters() -> list[ObservatoryAdapter]:
    _ensure_builtin()
    return [_REGISTRY[key] for key in sorted(_REGISTRY)]


def detect_adapter(path: str | Path) -> tuple[ObservatoryAdapter, float]:
    """Pick the adapter with the highest :meth:`identify` score (> 0)."""
    _ensure_builtin()
    target = Path(path)
    if not target.is_file():
        raise FileNotFoundError(target)
    scored = []
    for adapter in _REGISTRY.values():
        try:
            score = float(adapter.identify(target))
        except Exception as exc:  # identify must not raise; be defensive anyway
            logger.debug("Adapter %s identify failed: %s", adapter.name, exc)
            score = 0.0
        if score > 0:
            scored.append((score, adapter.name, adapter))
    if not scored:
        raise AdapterNotFoundError(
            f"No ASTRON adapter recognised {target.name}. Pass --adapter generic_fits "
            "for a plain FITS image, or see 'astron observatories'."
        )
    scored.sort(key=lambda item: (-item[0], item[1]))
    return scored[0][2], scored[0][0]


def open_dataset(path: str | Path, adapter: str | None = None, **options: Any) -> Dataset:
    """Open any supported file. ``adapter`` forces a specific adapter by name."""
    target = Path(path)
    chosen = get_adapter(adapter) if adapter else detect_adapter(target)[0]
    logger.info("Opening %s with adapter '%s'", target.name, chosen.name)
    return chosen.open(target, **options)


def read_acquisition_record(path: Path, sha256: str) -> dict[str, Any] | None:
    """Return the download sidecar if it exists *and* its checksum matches."""
    sidecar = path.with_name(path.name + SIDECAR_SUFFIX)
    if not sidecar.is_file():
        return None
    try:
        record = json.loads(sidecar.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    if record.get("sha256") != sha256:
        logger.warning("Acquisition sidecar for %s does not match the file checksum; ignored.", path.name)
        return None
    return record


def classify_kind(
    acquisition: dict[str, Any] | None,
    *,
    simulated: bool = False,
    synthetic: bool = False,
    observatory: str,
) -> tuple[DataKind, str]:
    """Shared, conservative DataKind decision."""
    if synthetic:
        return DataKind.SYNTHETIC, "File declares itself synthetic. It is not a telescope observation."
    if simulated:
        return DataKind.SIMULATION, f"Metadata identifies an instrument simulation, not a {observatory} exposure."
    if acquisition and acquisition.get("archive"):
        return (
            DataKind.OBSERVATION,
            f"Downloaded by ASTRON from {acquisition['archive']} "
            f"(product {acquisition.get('archive_id')}); checksum matches the acquisition record.",
        )
    return (
        DataKind.UNVERIFIED,
        f"The {observatory} reader accepted this file, but ASTRON has no acquisition record "
        "proving it is an archive observation. Download it with 'astron download' or treat "
        "results as unverified.",
    )


_BUILTIN_LOADED = False


def _ensure_builtin() -> None:
    global _BUILTIN_LOADED
    if _BUILTIN_LOADED:
        return
    _BUILTIN_LOADED = True
    from astron.adapters import (  # noqa: F401  (import registers adapters)
        alma,
        eso,
        euclid,
        generic_fits,
        hubble,
        jwst,
        roman,
        rubin,
        synthetic,
        tess,
    )
