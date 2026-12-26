"""Every supported archive in one table.

``evidence`` records how an endpoint is known, because endpoints change and a wrong one fails in confusing ways:

* ``verified``: queries and downloads were run against the live service, in December 2026;
* ``documented``: stated in the archive's own documentation;
* ``client``: taken from the released astroquery client;
* ``unconfirmed``: entered from general knowledge and not confirmed anywhere yet.

``achird radio archives --check`` contacts the services and reports what answers now.
"""

from __future__ import annotations

from dataclasses import dataclass

from achird_radio.core.errors import InvalidDataError


@dataclass(frozen=True)
class Archive:
    key: str
    name: str
    operator: str
    regime: str
    contents: str
    tap: str | None = None
    obscore: str | None = "ivoa.obscore"  # ObsCore table, if there is one
    portal: str = ""
    client: str = ""  # module that handles it
    auth: str = "none"  # what non-public or staged data need
    hosts: tuple[str, ...] = ()  # download hosts; a leading dot allows subdomains
    max_parallel: int = 4
    evidence: str = "unconfirmed"
    note: str = ""


ARCHIVES: dict[str, Archive] = {a.key: a for a in (
    # --- ASTRON
    Archive("astron_vo", "ASTRON Virtual Observatory", "ASTRON", "radio", "LoTSS, LoLSS, TGSS ADR, MSSS, LBCS, Apertif and its deep mosaics, WSRT/SAURON",
            tap="https://vo.astron.nl/__system__/tap/run/tap", portal="https://vo.astron.nl", client="astron_vo",
            hosts=("vo.astron.nl", ".astron.nl", ".repository.surf.nl"), evidence="verified",
            note="LoTSS DR3 mosaics are redirected to the SURF Data Repository, Apertif files to alta.astron.nl."),
    Archive("lofar_lta", "LOFAR Long Term Archive", "ASTRON, SURF, FZ Jülich, PSNC", "radio", "Measurement Sets, beam-formed data, pulsar products",
            portal="https://lta.lofar.eu", client="lta", auth="StageIT token (all staging, also of public data); project membership for proprietary data",
            hosts=(".surfsara.nl", ".grid.sara.nl", ".fz-juelich.de", ".psnc.pl"), max_parallel=4, evidence="documented",
            note="Data are on tape and must be staged first. ASTRON asks for no more than four parallel transfers."),
    Archive("lofar_surveys", "LOFAR Surveys", "LOFAR Surveys KSP", "radio", "LoTSS DR1-DR3, deep fields, LoTSS-HR, LoLSS, LoDeSS, value-added catalogues",
            portal="https://lofar-surveys.org", client="lofar_surveys",
            hosts=("lofar-surveys.org", "www.lofar-surveys.org", "repository.surfsara.nl", "public.spider.surfsara.nl", ".repository.surf.nl"), evidence="verified"),
    Archive("apertif", "Apertif (ALTA)", "ASTRON", "radio", "Imaging DR1 and DR2: continuum, polarisation and HI cubes, visibilities. Time-domain DR1 and DR2: filterbank data",
            tap="https://vo.astron.nl/__system__/tap/run/tap", portal="https://vo.astron.nl", client="apertif",
            hosts=("alta.astron.nl", "vo.astron.nl", ".astron.nl"), evidence="documented",
            note="Raw visibilities and most time-domain pointings are on tape; the ASTRON help desk stages them."),
    # --- other radio archives
    Archive("nrao", "NRAO Archive", "NRAO", "radio", "VLA, VLBA, GBT and ALMA data served by NRAO", tap="https://data.nrao.edu/tap",
            obscore="tap_schema.obscore", portal="https://data.nrao.edu", client="radio", auth="NRAO account for proprietary data",
            hosts=(".nrao.edu",), evidence="client", note="The ObsCore table is tap_schema.obscore. Data requests are made in the portal and delivered by e-mail."),
    Archive("alma", "ALMA Science Archive", "ESO, NRAO, NAOJ", "mm", "Raw and calibrated visibilities, images and cubes", tap="https://almascience.eso.org/tap",
            portal="https://almascience.eso.org/aq", client="radio", auth="ALMA account for proprietary data",
            hosts=("almascience.org", "almascience.eso.org", "almascience.nrao.edu", "almascience.nao.ac.jp"), evidence="verified"),
    Archive("casda", "CASDA", "CSIRO", "radio", "ASKAP images, cubes, catalogues and visibilities", tap="https://casda.csiro.au/casda_vo_tools/tap",
            portal="https://research.csiro.au/casda", client="radio", auth="OPAL account for every download", hosts=(".csiro.au",), evidence="client"),
    Archive("atoa", "Australia Telescope Online Archive", "CSIRO", "radio", "ATCA, Parkes and Mopra", tap="https://atoavo.atnf.csiro.au/tap",
            portal="https://atoa.atnf.csiro.au", client="radio", auth="OPAL account", hosts=(".csiro.au",), evidence="documented",
            note="Being moved into CASDA, so this service may close."),
    Archive("meerkat", "MeerKAT archive", "SARAO", "radio", "Raw visibilities (katdal), SDP products", obscore=None, portal="https://archive.sarao.ac.za",
            client="radio", auth="SARAO account; each observation has a tokenised link", hosts=(".kat.ac.za", ".sarao.ac.za"), evidence="documented",
            note="No TAP service was found. Search in the portal, copy the tokenised link, and open it with katdal."),
    Archive("gmrt", "GMRT Online Archive", "NCRA-TIFR", "radio", "GMRT and uGMRT visibilities (FITS, LTA)", obscore=None,
            portal="https://naps.ncra.tifr.res.in/goa", client="radio", auth="account for requests", hosts=(".ncra.tifr.res.in",), evidence="documented",
            note="Web portal only. TGSS ADR images made from GMRT data are in the ASTRON VO."),
    Archive("emerlin", "e-MERLIN archive", "Jodrell Bank", "radio", "e-MERLIN visibilities and pipeline products", obscore=None,
            portal="https://www.e-merlin.ac.uk/archive", client="radio", auth="request to the observatory", evidence="unconfirmed", note="Web portal only."),
    # --- NASA, ESA, ESO and others
    Archive("mast", "MAST", "STScI (NASA)", "uv-optical-ir", "HST, JWST, Roman, TESS, Kepler/K2, GALEX, Pan-STARRS", portal="https://mast.stsci.edu", obscore=None,
            client="space", auth="MAST_API_TOKEN for proprietary data", hosts=("mast.stsci.edu", "archive.stsci.edu"), evidence="verified"),
    Archive("esa_hst", "ESA Hubble Science Archive", "ESA", "uv-optical-ir", "HST", tap="https://hst.esac.esa.int/tap-server/tap", portal="https://hst.esac.esa.int",
            client="space", hosts=("hst.esac.esa.int",), evidence="client"),
    Archive("esa_jwst", "ESA JWST Science Archive", "ESA", "ir", "JWST", tap="https://jwst.esac.esa.int/server/tap", portal="https://jwst.esac.esa.int",
            client="space", hosts=("jwst.esac.esa.int",)),
    Archive("eso", "ESO Science Archive", "ESO", "optical-ir-mm", "VLT, VISTA, VST, APEX and La Silla", tap="https://archive.eso.org/tap_obs", portal="https://archive.eso.org",
            client="space", auth="ESO account for proprietary data", hosts=("archive.eso.org", "dataportal.eso.org"), evidence="client"),
    Archive("heasarc", "HEASARC", "NASA", "x-ray-gamma", "Chandra, XMM-Newton, Swift, NuSTAR, Fermi, ROSAT, eROSITA", tap="https://heasarc.gsfc.nasa.gov/xamin/vo/tap", obscore=None,
            portal="https://heasarc.gsfc.nasa.gov", client="space", hosts=("heasarc.gsfc.nasa.gov",), evidence="client", note="One table per mission, for example chanmaster and xmmmaster."),
    Archive("chandra", "Chandra Data Archive", "CXC", "x-ray", "Chandra observations", tap="https://cda.cfa.harvard.edu/cxctap", portal="https://cda.cfa.harvard.edu/chaser",
            client="space", hosts=("cda.cfa.harvard.edu", "cxc.cfa.harvard.edu")),
    Archive("xmm", "XMM-Newton Science Archive", "ESA", "x-ray", "XMM-Newton observations and 4XMM", tap="https://nxsa.esac.esa.int/tap-server/tap", obscore=None,
            portal="https://nxsa.esac.esa.int", client="space", hosts=("nxsa.esac.esa.int",), evidence="client"),
    Archive("gaia", "Gaia Archive", "ESA", "optical", "Gaia DR3 and earlier", tap="https://gea.esac.esa.int/tap-server/tap", obscore=None, portal="https://gea.esac.esa.int/archive",
            client="space", hosts=("gea.esac.esa.int",), evidence="client"),
    Archive("vizier", "VizieR", "CDS", "all", "More than 20 000 published catalogues", tap="https://tapvizier.cds.unistra.fr/TAPVizieR/tap", obscore=None,
            portal="https://vizier.cds.unistra.fr", client="catalogs", hosts=(".unistra.fr",), max_parallel=2),
    Archive("simbad", "SIMBAD", "CDS", "all", "Object identifications and literature", tap="https://simbad.cds.unistra.fr/simbad/sim-tap", obscore=None,
            portal="https://simbad.cds.unistra.fr", client="catalogs", hosts=(".unistra.fr",), max_parallel=2, evidence="client"),
    Archive("ned", "NED", "Caltech/IPAC", "all", "Extragalactic objects, redshifts and photometry", tap="https://ned.ipac.caltech.edu/tap", obscore=None,
            portal="https://ned.ipac.caltech.edu", client="catalogs", hosts=("ned.ipac.caltech.edu",)),
    Archive("irsa", "IRSA", "Caltech/IPAC", "ir", "WISE, 2MASS, Spitzer, Herschel, ZTF, Euclid", tap="https://irsa.ipac.caltech.edu/TAP", portal="https://irsa.ipac.caltech.edu",
            client="catalogs", hosts=("irsa.ipac.caltech.edu",), evidence="client"),
    Archive("sdss", "SDSS", "SDSS", "optical", "Imaging and spectroscopy", obscore=None, portal="https://www.sdss.org", client="catalogs",
            hosts=("data.sdss.org", "dr17.sdss.org", "skyserver.sdss.org"), evidence="client"),
    Archive("cadc", "CADC", "NRC Canada", "all", "CFHT, JCMT, Gemini and VLASS images", tap="https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus",
            portal="https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca", client="unified", hosts=(".cadc-ccda.hia-iha.nrc-cnrc.gc.ca",)),
)}


def get(key: str) -> Archive:
    if key not in ARCHIVES:
        raise InvalidDataError(f"Unknown archive {key!r}; available: {sorted(ARCHIVES)}.")
    return ARCHIVES[key]


def obscore_archives() -> list[str]:
    return [k for k, a in ARCHIVES.items() if a.tap and a.obscore]
