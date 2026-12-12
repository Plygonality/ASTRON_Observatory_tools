"""Reference catalogue definitions.

Each :class:`CatalogSpec` records where a catalogue lives (VizieR table ID,
SIMBAD, or a local file), which columns hold position, positional uncertainty,
proper motion, identifier and photometry, the reference epoch of its
positions, its sky coverage, and the citation to use.

Column names are *candidates*: the first one present in a returned table is
used. When no uncertainty column is present the spec's ``default_err_arcsec``
is used and the match records ``pos_err_source="ASSUMED"``.

VizieR identifiers and column names were transcribed from the VizieR
ReadMe files and must be checked by the live tests (``pytest -m live``) when
ASTRON is run with network access. Coverage limits are approximate and are
used only to report ``NOT_COVERED`` honestly; an approximate limit is never
used to claim that a source is absent from a survey.
"""

from __future__ import annotations

from dataclasses import dataclass, field

ALL_SKY = "ALL_SKY"
DEC_RANGE = "DEC_RANGE"
PARTIAL_UNKNOWN = "PARTIAL_UNKNOWN"  # footprint not modelled: an empty field is reported, not interpreted


@dataclass(frozen=True)
class CatalogSpec:
    key: str
    name: str
    service: str  # "vizier" | "simbad" | "local"
    catalog_id: str | None
    regime: str
    ra_cols: tuple[str, ...] = ("RAJ2000", "RA_ICRS", "ra", "RA")
    dec_cols: tuple[str, ...] = ("DEJ2000", "DE_ICRS", "dec", "DEC")
    err_cols: tuple[tuple[str, ...], ...] = ()  # ((major-ish, ...), (minor-ish, ...)) candidates
    err_unit: str = "arcsec"  # "arcsec" | "mas"
    default_err_arcsec: float = 1.0
    systematic_arcsec: float = 0.1
    epoch: float | None = 2000.0
    pm_cols: tuple[str, str] | None = None  # mas/yr, pmra includes cos(dec)
    id_cols: tuple[str, ...] = ()
    mag_cols: tuple[str, ...] = ()
    coverage: str = ALL_SKY
    dec_min: float = -90.0
    dec_max: float = 90.0
    citation: str = ""
    note: str = ""
    extra: dict = field(default_factory=dict, compare=False)

    def covers(self, dec_deg: float) -> str:
        """``COVERED``, ``OUTSIDE_FOOTPRINT`` or ``UNKNOWN`` for a declination."""
        if self.coverage == ALL_SKY:
            return "COVERED"
        if self.coverage == DEC_RANGE:
            return "COVERED" if self.dec_min <= dec_deg <= self.dec_max else "OUTSIDE_FOOTPRINT"
        return "UNKNOWN"


CATALOGS: dict[str, CatalogSpec] = {}


def _add(spec: CatalogSpec) -> None:
    CATALOGS[spec.key] = spec


_add(CatalogSpec(
    "gaia_dr3", "Gaia DR3", "vizier", "I/355/gaiadr3", "optical",
    ra_cols=("RA_ICRS",), dec_cols=("DE_ICRS",),
    err_cols=(("e_RA_ICRS",), ("e_DE_ICRS",)), err_unit="mas", default_err_arcsec=0.01,
    systematic_arcsec=0.02, epoch=2016.0, pm_cols=("pmRA", "pmDE"),
    id_cols=("Source", "DR3Name"), mag_cols=("Gmag", "BPmag", "RPmag"),
    citation="Gaia Collaboration, Vallenari et al. 2023, A&A 674, A1",
    note="Positions at epoch J2016.0; propagated with proper motion when the observation date is known."))
_add(CatalogSpec(
    "2mass", "2MASS Point Source Catalogue", "vizier", "II/246/out", "near-infrared",
    err_cols=(("errMaj",), ("errMin",)), default_err_arcsec=0.1, systematic_arcsec=0.1, epoch=2000.0,
    id_cols=("2MASS",), mag_cols=("Jmag", "Hmag", "Kmag"),
    citation="Skrutskie et al. 2006, AJ 131, 1163",
    note="Observed 1997-2001; positions are given at the observation epoch (~J2000)."))
_add(CatalogSpec(
    "allwise", "AllWISE", "vizier", "II/328/allwise", "mid-infrared",
    err_cols=(("eeMaj",), ("eeMin",)), default_err_arcsec=0.3, systematic_arcsec=0.1, epoch=2010.5,
    id_cols=("AllWISE",), mag_cols=("W1mag", "W2mag", "W3mag", "W4mag"),
    citation="Cutri et al. 2013, AllWISE Explanatory Supplement",
    note="WISE resolution ~6 arcsec: one AllWISE source can correspond to several high-resolution sources."))
_add(CatalogSpec(
    "unwise", "unWISE", "vizier", "II/363/unwise", "mid-infrared",
    err_cols=(("e_RAJ2000",), ("e_DEJ2000",)), default_err_arcsec=0.5, systematic_arcsec=0.1, epoch=2015.0,
    id_cols=("objID", "unWISE"), mag_cols=("W1mag", "W2mag", "FW1", "FW2"),
    citation="Schlafly, Meisner & Green 2019, ApJS 240, 30",
    note="Positional-error columns not guaranteed; default 0.5 arcsec assumed if absent."))
_add(CatalogSpec(
    "ps1", "Pan-STARRS1 DR1", "vizier", "II/349/ps1", "optical",
    err_cols=(("e_RAJ2000",), ("e_DEJ2000",)), default_err_arcsec=0.1, systematic_arcsec=0.05, epoch=2012.0,
    id_cols=("objID",), mag_cols=("gmag", "rmag", "imag", "zmag", "ymag"),
    coverage=DEC_RANGE, dec_min=-30.0, dec_max=90.0,
    citation="Chambers et al. 2016, arXiv:1612.05560"))
_add(CatalogSpec(
    "sdss_dr16", "SDSS DR16 photometric catalogue", "vizier", "V/154/sdss16", "optical",
    ra_cols=("RA_ICRS",), dec_cols=("DE_ICRS",), err_cols=(("e_RA_ICRS",), ("e_DE_ICRS",)),
    default_err_arcsec=0.1, systematic_arcsec=0.05, epoch=2005.0,
    id_cols=("objID", "SDSS16"), mag_cols=("umag", "gmag", "rmag", "imag", "zmag"),
    coverage=PARTIAL_UNKNOWN, citation="Ahumada et al. 2020, ApJS 249, 3",
    note="Footprint not modelled: an empty query is reported as 'no source returned', not as absence."))
_add(CatalogSpec(
    "nvss", "NVSS (1.4 GHz)", "vizier", "VIII/65/nvss", "radio",
    err_cols=(), default_err_arcsec=5.0, systematic_arcsec=0.5, epoch=1995.0,
    id_cols=("NVSS",), mag_cols=("S1.4",),
    coverage=DEC_RANGE, dec_min=-40.0, dec_max=90.0,
    citation="Condon et al. 1998, AJ 115, 1693",
    note="45 arcsec beam; position errors depend on flux (1 to >7 arcsec); a 5 arcsec default is used."))
_add(CatalogSpec(
    "first", "FIRST (1.4 GHz)", "vizier", "VIII/92/first14", "radio",
    err_cols=(), default_err_arcsec=1.0, systematic_arcsec=0.1, epoch=2000.0,
    id_cols=("FIRST",), mag_cols=("Fpeak", "Fint"), coverage=PARTIAL_UNKNOWN,
    citation="Helfand, White & Becker 2015, ApJ 801, 26",
    note="5 arcsec beam; footprint ~10,600 deg^2 not modelled."))
_add(CatalogSpec(
    "rosat_2rxs", "ROSAT 2RXS (X-ray)", "vizier", "J/A+A/588/A103/cat2rxs", "x-ray",
    err_cols=(), default_err_arcsec=15.0, systematic_arcsec=5.0, epoch=1991.0,
    id_cols=("2RXS", "IAUName"), mag_cols=("Rate",),
    citation="Boller et al. 2016, A&A 588, A103",
    note="Positional errors are tens of arcsec: matches are associations, not identifications."))
_add(CatalogSpec(
    "simbad", "SIMBAD", "simbad", None, "multi",
    ra_cols=("ra", "RA_d", "RA"), dec_cols=("dec", "DEC_d", "DEC"),
    err_cols=(("coo_err_maj", "COO_ERR_MAJA"), ("coo_err_min", "COO_ERR_MINA")), err_unit="mas",
    default_err_arcsec=1.0, systematic_arcsec=0.2, epoch=2000.0, id_cols=("main_id", "MAIN_ID"),
    mag_cols=(), citation="Wenger et al. 2000, A&AS 143, 9",
    note="Literature compilation: object types are literature classifications, positions are heterogeneous."))


def custom_vizier(catalog_id: str, key: str | None = None, *, name: str | None = None,
                  regime: str = "unknown", default_err_arcsec: float = 1.0, **kwargs) -> CatalogSpec:
    """Spec for any VizieR table (e.g. XMM, Chandra, Legacy Surveys releases)."""
    spec = CatalogSpec(key or catalog_id, name or catalog_id, "vizier", catalog_id, regime,
                       default_err_arcsec=default_err_arcsec, coverage=kwargs.pop("coverage", PARTIAL_UNKNOWN),
                       note=kwargs.pop("note", "User-defined VizieR table."), **kwargs)
    CATALOGS.setdefault(spec.key, spec)
    return spec


def local_catalog(key: str, *, regime: str = "unknown", default_err_arcsec: float = 1.0, **kwargs) -> CatalogSpec:
    """Spec for a user-supplied table (CSV/ECSV/FITS) passed to :func:`crossmatch` as ``tables``."""
    return CatalogSpec(key, kwargs.pop("name", key), "local", None, regime,
                       default_err_arcsec=default_err_arcsec, coverage=kwargs.pop("coverage", PARTIAL_UNKNOWN), **kwargs)


def get_spec(key: str) -> CatalogSpec:
    try:
        return CATALOGS[key]
    except KeyError as exc:
        raise KeyError(f"Unknown catalogue {key!r}; known: {', '.join(sorted(CATALOGS))}. "
                       "Use custom_vizier() for other VizieR tables.") from exc


DEFAULT_CATALOGS = ("gaia_dr3", "simbad", "ps1", "2mass", "allwise")
