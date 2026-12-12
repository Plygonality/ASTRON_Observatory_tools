"""Instrument-specific data-quality (DQ) flag dictionaries and masking policies.

Bit *values* are shared by accident between some instruments and mean
different things elsewhere (Roman bit 4 is ``GW_AFFECTED_DATA``; JWST bit 4 is
``OUTLIER``; HST bit 4 is "hot pixel"). ASTRON therefore never interprets a DQ
plane without the dictionary its adapter attached. A plane with no dictionary
is treated as an opaque integer mask.

Each flag carries a *category*. Categories decide what the artefact inspector
treats as a reason for review, which fixes RomanArtifactLens finding C-05:
reference-file conditions such as ``LOW_QE`` are context, not a defect at the
source.

Policies
--------
``DEFAULT``          exclude the flags the instrument team recommends excluding
                     (``default_exclude``) plus any bit the dictionary does not name.
``EXCLUDE_NONZERO``  exclude every pixel with any bit set.
``INCLUDE_ALL``      use every finite pixel regardless of DQ.
A missing DQ plane is never treated as zeros: the mask then contains only
non-finite science pixels and the run records ``dq_status=ABSENT``.

Sources of the tables are recorded in :attr:`DQDictionary.source`. Snapshots
are transcribed from documentation and must be re-checked when instrument
teams change flag definitions; when the official package
(``roman_datamodels`` or ``stdatamodels``) is importable its table is used
instead and the source string names the installed version.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np

from astron.core.errors import InvalidDataError

# Flag categories ------------------------------------------------------------
EXCLUSION = "EXCLUSION"  # instrument team recommends excluding the pixel
EXPOSURE_CONDITION = "EXPOSURE_CONDITION"  # event in this exposure (jump, saturation, CR)
DETECTOR_REFERENCE = "DETECTOR_REFERENCE"  # static detector property from reference files
RELIABILITY = "RELIABILITY"  # calibration value marked unreliable
GEOMETRIC = "GEOMETRIC"  # non-science / reference pixel / off-footprint
RESERVED = "RESERVED"
INFORMATIONAL = "INFORMATIONAL"

REVIEW_CATEGORIES = frozenset({EXCLUSION, EXPOSURE_CONDITION})

POLICIES = ("DEFAULT", "EXCLUDE_NONZERO", "INCLUDE_ALL")


@dataclass(frozen=True)
class DQFlag:
    name: str
    value: int
    category: str
    meaning: str = ""


@dataclass(frozen=True)
class DQDictionary:
    """Named bits for one instrument's DQ convention."""

    name: str
    source: str
    flags: tuple[DQFlag, ...]
    default_exclude: frozenset[str] = field(default_factory=frozenset)
    note: str = ""

    @property
    def named_bits(self) -> int:
        bits = 0
        for flag in self.flags:
            bits |= int(flag.value)
        return bits

    def by_name(self, name: str) -> DQFlag | None:
        for flag in self.flags:
            if flag.name == name:
                return flag
        return None

    def bits_for(self, names: Iterable[str]) -> int:
        bits = 0
        for name in names:
            flag = self.by_name(name)
            if flag is None:
                raise InvalidDataError(f"DQ dictionary {self.name} has no flag named {name!r}.")
            bits |= int(flag.value)
        return bits

    def decompose(self, value: int) -> dict[str, list]:
        """Split one integer into named flags and unknown bit values (bitwise AND)."""
        value = int(value)
        named = [flag.name for flag in self.flags if flag.value and value & flag.value]
        unknown_bits = value & ~self.named_bits
        unknown = [1 << bit for bit in range(64) if unknown_bits >> bit & 1]
        return {"named": named, "unknown_bit_values": unknown}

    def category_of(self, name: str) -> str:
        flag = self.by_name(name)
        return flag.category if flag else "UNKNOWN"

    def to_dict(self) -> dict:
        return {
            "name": self.name,
            "source": self.source,
            "note": self.note,
            "default_exclude": sorted(self.default_exclude),
            "flags": [
                {"name": f.name, "value": f.value, "category": f.category, "meaning": f.meaning}
                for f in self.flags
            ],
        }


def quality_mask(
    science: np.ndarray,
    dq: np.ndarray | None,
    dictionary: DQDictionary | None,
    policy: str = "DEFAULT",
) -> np.ndarray:
    """Boolean mask, True where a pixel must not be used.

    Non-finite science pixels are always masked. With no dictionary, the
    ``DEFAULT`` policy falls back to ``EXCLUDE_NONZERO`` because the bits have
    no documented meaning; :func:`applied_policy` reports that fallback.
    """
    if policy not in POLICIES:
        raise InvalidDataError(f"Unknown DQ policy {policy!r}; expected one of {POLICIES}.")
    bad = ~np.isfinite(np.asarray(science))
    if dq is None or policy == "INCLUDE_ALL":
        return bad
    values = np.asarray(dq)
    if values.shape != bad.shape:
        raise InvalidDataError(f"DQ shape {values.shape} does not match science {bad.shape}.")
    if policy == "EXCLUDE_NONZERO" or dictionary is None:
        return bad | (values != 0)
    bits = values.astype(np.uint64, copy=False)
    exclude = np.uint64(dictionary.bits_for(dictionary.default_exclude))
    unnamed = np.uint64(~dictionary.named_bits & 0xFFFFFFFFFFFFFFFF)
    return bad | ((bits & exclude) != 0) | ((bits & unnamed) != 0)


def applied_policy(requested: str, dq_present: bool, dictionary: DQDictionary | None) -> str:
    """The policy that actually built the mask, for the run record."""
    if not dq_present:
        return "NO_DQ_ARRAY"
    if requested == "DEFAULT" and dictionary is None:
        return "EXCLUDE_NONZERO (no flag dictionary for this DQ plane)"
    if requested == "DEFAULT" and dictionary is not None:
        return f"DEFAULT[{dictionary.name}: exclude {sorted(dictionary.default_exclude)} + unnamed bits]"
    return requested


def _flags(rows: Iterable[tuple[str, int, str, str]]) -> tuple[DQFlag, ...]:
    return tuple(DQFlag(name, value, category, meaning) for name, value, category, meaning in rows)


# --- Roman WFI pixel flags ---------------------------------------------------
_ROMAN_ROWS = [
    ("DO_NOT_USE", 1 << 0, EXCLUSION, "Pipeline recommends excluding the pixel."),
    ("SATURATED", 1 << 1, EXPOSURE_CONDITION, "Saturation recorded in this exposure."),
    ("JUMP_DET", 1 << 2, EXPOSURE_CONDITION, "Ramp jump, often a cosmic ray; not proof of one."),
    ("DROPOUT", 1 << 3, EXPOSURE_CONDITION, "Data lost in transmission."),
    ("GW_AFFECTED_DATA", 1 << 4, EXPOSURE_CONDITION, "Affected by guide-window readout."),
    ("PERSISTENCE", 1 << 5, EXPOSURE_CONDITION, "High persistence."),
    ("AD_FLOOR", 1 << 6, EXPOSURE_CONDITION, "Below the A/D floor."),
    ("OUTLIER", 1 << 7, EXPOSURE_CONDITION, "Flagged by outlier detection."),
    ("UNRELIABLE_ERROR", 1 << 8, RELIABILITY, "Uncertainty flagged unreliable."),
    ("NON_SCIENCE", 1 << 9, GEOMETRIC, "Not a science pixel."),
    ("DEAD", 1 << 10, DETECTOR_REFERENCE, "Dead pixel (reference file)."),
    ("HOT", 1 << 11, DETECTOR_REFERENCE, "Hot pixel (reference file)."),
    ("WARM", 1 << 12, DETECTOR_REFERENCE, "Warm pixel (reference file)."),
    ("LOW_QE", 1 << 13, DETECTOR_REFERENCE, "Low quantum efficiency (reference file)."),
    ("TELEGRAPH", 1 << 15, DETECTOR_REFERENCE, "Telegraph pixel."),
    ("NONLINEAR", 1 << 16, DETECTOR_REFERENCE, "Highly nonlinear pixel."),
    ("BAD_REF_PIXEL", 1 << 17, DETECTOR_REFERENCE, "Unusable reference pixel."),
    ("NO_FLAT_FIELD", 1 << 18, RELIABILITY, "No flat-field value."),
    ("NO_GAIN_VALUE", 1 << 19, RELIABILITY, "No gain value."),
    ("NO_LIN_CORR", 1 << 20, RELIABILITY, "No linearity correction."),
    ("NO_SAT_CHECK", 1 << 21, RELIABILITY, "No saturation check."),
    ("UNRELIABLE_BIAS", 1 << 22, RELIABILITY, "Bias variance large."),
    ("UNRELIABLE_DARK", 1 << 23, RELIABILITY, "Dark variance large."),
    ("UNRELIABLE_SLOPE", 1 << 24, RELIABILITY, "Slope variance large."),
    ("UNRELIABLE_FLAT", 1 << 25, RELIABILITY, "Flat variance large."),
    ("RESERVED_5", 1 << 26, RESERVED, "Reserved."),
    ("RESERVED_6", 1 << 27, RESERVED, "Reserved."),
    ("UNRELIABLE_RESET", 1 << 28, RELIABILITY, "Reset-anomaly sensitive."),
    ("RESERVED_7", 1 << 29, RESERVED, "Reserved."),
    ("OTHER_BAD_PIXEL", 1 << 30, DETECTOR_REFERENCE, "Catch-all bad pixel."),
    ("REFERENCE_PIXEL", 1 << 31, GEOMETRIC, "Reference pixel."),
]


def roman_dictionary() -> DQDictionary:
    """Roman WFI pixel DQ. Uses ``roman_datamodels.dqflags.pixel`` when installed."""
    try:
        from importlib.metadata import version

        from roman_datamodels.dqflags import pixel

        installed = {flag.name: int(flag) for flag in pixel if int(flag) != 0}
        known = {row[0]: row for row in _ROMAN_ROWS}
        rows = []
        for name, value in installed.items():
            base = known.get(name)
            category = base[2] if base else INFORMATIONAL
            meaning = base[3] if base else "Named by roman_datamodels; no ASTRON description."
            rows.append((name, value, category, meaning))
        source = f"roman_datamodels.dqflags.pixel {version('roman_datamodels')}"
    except ImportError:
        rows = _ROMAN_ROWS
        source = "ASTRON snapshot of roman_datamodels 1.2.0 pixel flags (bit 14 unassigned)"
    return DQDictionary(
        name="ROMAN_WFI_PIXEL",
        source=source,
        flags=_flags(rows),
        default_exclude=frozenset({"DO_NOT_USE"}),
        note=(
            "Roman documentation recommends excluding DO_NOT_USE, including when it is "
            "combined with other bits. Other named bits are retained by default."
        ),
    )


# --- JWST pixel flags --------------------------------------------------------
_JWST_ROWS = [
    ("DO_NOT_USE", 1 << 0, EXCLUSION, "Pipeline recommends excluding the pixel."),
    ("SATURATED", 1 << 1, EXPOSURE_CONDITION, "Saturated."),
    ("JUMP_DET", 1 << 2, EXPOSURE_CONDITION, "Jump detected in ramp (often a cosmic ray)."),
    ("DROPOUT", 1 << 3, EXPOSURE_CONDITION, "Data lost in transmission."),
    ("OUTLIER", 1 << 4, EXPOSURE_CONDITION, "Flagged by outlier detection."),
    ("PERSISTENCE", 1 << 5, EXPOSURE_CONDITION, "High persistence."),
    ("AD_FLOOR", 1 << 6, EXPOSURE_CONDITION, "Below the A/D floor."),
    ("CHARGELOSS", 1 << 7, EXPOSURE_CONDITION, "Charge migration."),
    ("UNRELIABLE_ERROR", 1 << 8, RELIABILITY, "Uncertainty unreliable."),
    ("NON_SCIENCE", 1 << 9, GEOMETRIC, "Not a science pixel."),
    ("DEAD", 1 << 10, DETECTOR_REFERENCE, "Dead pixel."),
    ("HOT", 1 << 11, DETECTOR_REFERENCE, "Hot pixel."),
    ("WARM", 1 << 12, DETECTOR_REFERENCE, "Warm pixel."),
    ("LOW_QE", 1 << 13, DETECTOR_REFERENCE, "Low quantum efficiency."),
    ("RC", 1 << 14, DETECTOR_REFERENCE, "RC pixel."),
    ("TELEGRAPH", 1 << 15, DETECTOR_REFERENCE, "Telegraph pixel."),
    ("NONLINEAR", 1 << 16, DETECTOR_REFERENCE, "Highly nonlinear."),
    ("BAD_REF_PIXEL", 1 << 17, DETECTOR_REFERENCE, "Bad reference pixel."),
    ("NO_FLAT_FIELD", 1 << 18, RELIABILITY, "No flat field."),
    ("NO_GAIN_VALUE", 1 << 19, RELIABILITY, "No gain."),
    ("NO_LIN_CORR", 1 << 20, RELIABILITY, "No linearity correction."),
    ("NO_SAT_CHECK", 1 << 21, RELIABILITY, "No saturation check."),
    ("UNRELIABLE_BIAS", 1 << 22, RELIABILITY, "Bias unreliable."),
    ("UNRELIABLE_DARK", 1 << 23, RELIABILITY, "Dark unreliable."),
    ("UNRELIABLE_SLOPE", 1 << 24, RELIABILITY, "Slope unreliable."),
    ("UNRELIABLE_FLAT", 1 << 25, RELIABILITY, "Flat unreliable."),
    ("OPEN", 1 << 26, DETECTOR_REFERENCE, "Open pixel."),
    ("ADJ_OPEN", 1 << 27, DETECTOR_REFERENCE, "Adjacent to open pixel."),
    ("FLUX_ESTIMATED", 1 << 28, INFORMATIONAL, "Flux estimated (e.g. from neighbours)."),
    ("MSA_FAILED_OPEN", 1 << 29, GEOMETRIC, "NIRSpec MSA failed-open shutter."),
    ("OTHER_BAD_PIXEL", 1 << 30, DETECTOR_REFERENCE, "Catch-all bad pixel."),
    ("REFERENCE_PIXEL", 1 << 31, GEOMETRIC, "Reference pixel."),
]


def jwst_dictionary() -> DQDictionary:
    """JWST pixel DQ. Uses ``stdatamodels.dqflags.pixel`` when installed."""
    rows = _JWST_ROWS
    source = (
        "ASTRON snapshot of the JWST pixel DQ table (JWST User Documentation, "
        "'Data Quality Flags'); verify against stdatamodels for your pipeline version"
    )
    try:
        from importlib.metadata import version

        from stdatamodels.dqflags import pixel  # type: ignore[import-not-found]

        known = {row[0]: row for row in _JWST_ROWS}
        rows = [
            (name, int(value), known.get(name, ("", 0, INFORMATIONAL, ""))[2],
             known.get(name, ("", 0, INFORMATIONAL, "Named by stdatamodels."))[3])
            for name, value in pixel.items()
            if int(value) != 0
        ]
        source = f"stdatamodels.dqflags.pixel {version('stdatamodels')}"
    except (ImportError, AttributeError):
        pass
    return DQDictionary(
        name="JWST_PIXEL",
        source=source,
        flags=_flags(rows),
        default_exclude=frozenset({"DO_NOT_USE"}),
        note="JWST documentation recommends excluding pixels with DO_NOT_USE set.",
    )


# --- HST ---------------------------------------------------------------------
_HST_COMMON = [
    ("REED_SOLOMON_ERROR", 1, EXPOSURE_CONDITION, "Reed-Solomon decoding error (telemetry)."),
    ("FILL", 2, EXPOSURE_CONDITION, "Data replaced by fill value."),
    ("BAD_DETECTOR_PIXEL", 4, DETECTOR_REFERENCE, "Bad detector pixel."),
    ("HOT_PIXEL", 16, DETECTOR_REFERENCE, "Hot pixel."),
    ("FULL_WELL_SATURATION", 256, EXPOSURE_CONDITION, "Full-well saturation."),
    ("COSMIC_RAY_DRIZZLE", 4096, EXPOSURE_CONDITION, "Cosmic ray flagged by AstroDrizzle."),
    ("COSMIC_RAY_CALIB", 8192, EXPOSURE_CONDITION, "Cosmic ray flagged by the calibration pipeline."),
    ("GHOST_CROSSTALK", 16384, INFORMATIONAL, "Ghost or crosstalk (manually flagged)."),
]
_HST_CCD_EXTRA = [
    ("DEPRECATED_8", 8, INFORMATIONAL, "Deprecated / unused in current calibration."),
    ("CTE_TAIL", 32, EXPOSURE_CONDITION, "CTE tail of a hot pixel."),
    ("WARM_PIXEL", 64, DETECTOR_REFERENCE, "Warm pixel."),
    ("BAD_COLUMN_BIAS", 128, DETECTOR_REFERENCE, "Bad column in bias."),
    ("BAD_REFERENCE_FLAT", 512, DETECTOR_REFERENCE, "Bad pixel in reference file (flat)."),
    ("CHARGE_TRAP_SINK", 1024, DETECTOR_REFERENCE, "Charge trap / sink pixel."),
    ("AD_SATURATION", 2048, EXPOSURE_CONDITION, "A-to-D saturation."),
]
_WFC3_IR_EXTRA = [
    ("DEVIANT_ZERO_READ", 8, EXPOSURE_CONDITION, "Deviant zero read (bias)."),
    ("UNSTABLE_RESPONSE", 32, DETECTOR_REFERENCE, "Unstable response."),
    ("WARM_PIXEL", 64, DETECTOR_REFERENCE, "Warm pixel."),
    ("BAD_REFERENCE_PIXEL", 128, DETECTOR_REFERENCE, "Bad reference pixel."),
    ("BAD_FLAT_BLOB", 512, DETECTOR_REFERENCE, "Bad flat-field value (blob)."),
    ("SIGNAL_IN_ZERO_READ", 2048, EXPOSURE_CONDITION, "Signal in zero read."),
]
_HST_SOURCE = (
    "ASTRON snapshot transcribed from the ACS and WFC3 Data Handbooks DQ tables; "
    "bit meanings differ between ACS/WFC3-UVIS and WFC3-IR. Verify against the handbook "
    "for your calibration epoch."
)
_HST_NOTE = (
    "HST drizzling convention treats any flagged pixel as bad unless its bits are "
    "explicitly allowed, so ASTRON's DEFAULT for HST excludes every named bit except "
    "GHOST_CROSSTALK and DEPRECATED_8 (informational)."
)


def _hst_dictionary(name: str, rows: list) -> DQDictionary:
    flags = _flags(rows)
    exclude = frozenset(
        f.name for f in flags if f.category not in (INFORMATIONAL, RESERVED)
    )
    return DQDictionary(name=name, source=_HST_SOURCE, flags=flags,
                        default_exclude=exclude, note=_HST_NOTE)


def hst_dictionary(instrument: str | None, detector: str | None) -> DQDictionary:
    inst = (instrument or "").upper()
    det = (detector or "").upper()
    if inst == "WFC3" and det == "IR":
        return _hst_dictionary("HST_WFC3_IR", _HST_COMMON + _WFC3_IR_EXTRA)
    if inst == "WFC3":
        return _hst_dictionary("HST_WFC3_UVIS", _HST_COMMON + _HST_CCD_EXTRA)
    return _hst_dictionary("HST_ACS", _HST_COMMON + _HST_CCD_EXTRA)


# --- TESS cadence QUALITY ----------------------------------------------------
_TESS_ROWS = [
    ("ATTITUDE_TWEAK", 1, EXCLUSION, "Spacecraft attitude tweak."),
    ("SAFE_MODE", 2, EXCLUSION, "Spacecraft in safe mode."),
    ("COARSE_POINT", 4, EXCLUSION, "Coarse pointing."),
    ("EARTH_POINT", 8, EXCLUSION, "Earth pointing."),
    ("ARGABRIGHTENING", 16, EXPOSURE_CONDITION, "Argabrightening event."),
    ("DESAT", 32, EXCLUSION, "Reaction-wheel desaturation (momentum dump)."),
    ("APERTURE_COSMIC", 64, EXPOSURE_CONDITION, "Cosmic ray in optimal aperture."),
    ("MANUAL_EXCLUDE", 128, EXCLUSION, "Manually excluded cadence."),
    ("DISCONTINUITY", 256, EXPOSURE_CONDITION, "Discontinuity corrected."),
    ("IMPULSIVE_OUTLIER", 512, EXPOSURE_CONDITION, "Impulsive outlier."),
    ("COLLATERAL_COSMIC", 1024, EXPOSURE_CONDITION, "Cosmic ray in collateral data."),
    ("STRAYLIGHT", 2048, EXPOSURE_CONDITION, "Stray light from Earth or Moon."),
    ("STRAYLIGHT2", 4096, EXPOSURE_CONDITION, "Stray light (second flag)."),
    ("PLANET_SEARCH_EXCLUDE", 8192, INFORMATIONAL, "Excluded from SPOC planet search."),
    ("BAD_CALIBRATION_EXCLUDE", 16384, EXCLUSION, "Bad calibration."),
    ("INSUFFICIENT_TARGETS", 32768, INFORMATIONAL, "Too few targets for systematics correction."),
]


def tess_quality_dictionary() -> DQDictionary:
    return DQDictionary(
        name="TESS_CADENCE_QUALITY",
        source=(
            "ASTRON snapshot of the TESS Science Data Products Description QUALITY bits. "
            "Verify against the SDPDD for your sector."
        ),
        flags=_flags(_TESS_ROWS),
        default_exclude=frozenset(
            {"ATTITUDE_TWEAK", "SAFE_MODE", "COARSE_POINT", "EARTH_POINT", "DESAT",
             "MANUAL_EXCLUDE", "BAD_CALIBRATION_EXCLUDE"}
        ),
        note="DEFAULT removes pointing, momentum-dump, manual and bad-calibration cadences.",
    )


def rubin_mask_dictionary(header) -> DQDictionary | None:
    """Build a dictionary from LSST ``MP_<NAME> = <bit>`` mask-plane header keywords.

    Rubin (LSST Science Pipelines) Exposure FITS files describe their own mask
    planes, so this dictionary is read from the file rather than assumed.
    """
    rows = []
    for key in header:
        if not str(key).startswith("MP_"):
            continue
        name = str(key)[3:]
        bit = int(header[key])
        category = {
            "BAD": EXCLUSION, "NO_DATA": EXCLUSION, "SAT": EXPOSURE_CONDITION,
            "CR": EXPOSURE_CONDITION, "SUSPECT": EXPOSURE_CONDITION, "EDGE": GEOMETRIC,
            "INTRP": EXPOSURE_CONDITION, "DETECTED": INFORMATIONAL,
            "DETECTED_NEGATIVE": INFORMATIONAL, "CLIPPED": INFORMATIONAL,
            "CROSSTALK": EXPOSURE_CONDITION, "SENSOR_EDGE": GEOMETRIC,
            "STREAK": EXPOSURE_CONDITION, "UNMASKEDNAN": EXCLUSION,
        }.get(name, INFORMATIONAL)
        rows.append((name, 1 << bit, category, f"LSST mask plane {name} (bit {bit})."))
    if not rows:
        return None
    exclude = frozenset(r[0] for r in rows if r[0] in {"BAD", "NO_DATA", "SAT", "CR", "SUSPECT", "UNMASKEDNAN"})
    return DQDictionary(
        name="RUBIN_LSST_MASK",
        source="MP_* mask-plane keywords in this file's header",
        flags=_flags(rows),
        default_exclude=exclude,
        note="DETECTED and other informational planes are never used to exclude pixels.",
    )


def tess_default_bitmask() -> int:
    dictionary = tess_quality_dictionary()
    return dictionary.bits_for(dictionary.default_exclude)
