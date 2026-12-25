# Data sources

Made by `docs/generate.py` from `achird_radio.data_access`.

`achird-radio archives --check` contacts every service and reports which ones answer. In December 2026 the services marked *queries against the live service* were tested with real queries and downloads. The others were not contacted while version 0.1.0 was developed, so check them before you rely on one.

## Archives

| Key | Archive | Contents | Access | Module | Login | Address comes from |
|---|---|---|---|---|---|---|
| `astron_vo` | [ASTRON Virtual Observatory](https://vo.astron.nl) | LoTSS, LoLSS, TGSS ADR, MSSS, LBCS, Apertif and its deep mosaics, WSRT/SAURON | TAP | `astron_vo` | none | queries against the live service, December 2026 |
| `lofar_lta` | [LOFAR Long Term Archive](https://lta.lofar.eu) | Measurement Sets, beam-formed data, pulsar products | Portal or own API | `lta` | StageIT token (all staging, also of public data); project membership for proprietary data | the archive's own documentation |
| `lofar_surveys` | [LOFAR Surveys](https://lofar-surveys.org) | LoTSS DR1-DR3, deep fields, LoTSS-HR, LoLSS, LoDeSS, value-added catalogues | Portal or own API | `lofar_surveys` | none | queries against the live service, December 2026 |
| `apertif` | [Apertif (ALTA)](https://vo.astron.nl) | Imaging DR1 and DR2: continuum, polarisation and HI cubes, visibilities. Time-domain DR1 and DR2: filterbank data | TAP | `apertif` | none | the archive's own documentation |
| `nrao` | [NRAO Archive](https://data.nrao.edu) | VLA, VLBA, GBT and ALMA data served by NRAO | TAP | `radio` | NRAO account for proprietary data | the astroquery package |
| `alma` | [ALMA Science Archive](https://almascience.eso.org/aq) | Raw and calibrated visibilities, images and cubes | TAP | `radio` | ALMA account for proprietary data | queries against the live service, December 2026 |
| `casda` | [CASDA](https://research.csiro.au/casda) | ASKAP images, cubes, catalogues and visibilities | TAP | `radio` | OPAL account for every download | the astroquery package |
| `atoa` | [Australia Telescope Online Archive](https://atoa.atnf.csiro.au) | ATCA, Parkes and Mopra | TAP | `radio` | OPAL account | the archive's own documentation |
| `meerkat` | [MeerKAT archive](https://archive.sarao.ac.za) | Raw visibilities (katdal), SDP products | Portal or own API | `radio` | SARAO account; each observation has a tokenised link | the archive's own documentation |
| `gmrt` | [GMRT Online Archive](https://naps.ncra.tifr.res.in/goa) | GMRT and uGMRT visibilities (FITS, LTA) | Portal or own API | `radio` | account for requests | the archive's own documentation |
| `emerlin` | [e-MERLIN archive](https://www.e-merlin.ac.uk/archive) | e-MERLIN visibilities and pipeline products | Portal or own API | `radio` | request to the observatory | **not confirmed** |
| `mast` | [MAST](https://mast.stsci.edu) | HST, JWST, Roman, TESS, Kepler/K2, GALEX, Pan-STARRS | Portal or own API | `space` | MAST_API_TOKEN for proprietary data | queries against the live service, December 2026 |
| `esa_hst` | [ESA Hubble Science Archive](https://hst.esac.esa.int) | HST | TAP | `space` | none | the astroquery package |
| `esa_jwst` | [ESA JWST Science Archive](https://jwst.esac.esa.int) | JWST | TAP | `space` | none | **not confirmed** |
| `eso` | [ESO Science Archive](https://archive.eso.org) | VLT, VISTA, VST, APEX and La Silla | TAP | `space` | ESO account for proprietary data | the astroquery package |
| `heasarc` | [HEASARC](https://heasarc.gsfc.nasa.gov) | Chandra, XMM-Newton, Swift, NuSTAR, Fermi, ROSAT, eROSITA | TAP | `space` | none | the astroquery package |
| `chandra` | [Chandra Data Archive](https://cda.cfa.harvard.edu/chaser) | Chandra observations | TAP | `space` | none | **not confirmed** |
| `xmm` | [XMM-Newton Science Archive](https://nxsa.esac.esa.int) | XMM-Newton observations and 4XMM | TAP | `space` | none | the astroquery package |
| `gaia` | [Gaia Archive](https://gea.esac.esa.int/archive) | Gaia DR3 and earlier | TAP | `space` | none | the astroquery package |
| `vizier` | [VizieR](https://vizier.cds.unistra.fr) | More than 20 000 published catalogues | TAP | `catalogs` | none | **not confirmed** |
| `simbad` | [SIMBAD](https://simbad.cds.unistra.fr) | Object identifications and literature | TAP | `catalogs` | none | the astroquery package |
| `ned` | [NED](https://ned.ipac.caltech.edu) | Extragalactic objects, redshifts and photometry | TAP | `catalogs` | none | **not confirmed** |
| `irsa` | [IRSA](https://irsa.ipac.caltech.edu) | WISE, 2MASS, Spitzer, Herschel, ZTF, Euclid | TAP | `catalogs` | none | the astroquery package |
| `sdss` | [SDSS](https://www.sdss.org) | Imaging and spectroscopy | Portal or own API | `catalogs` | none | the astroquery package |
| `cadc` | [CADC](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca) | CFHT, JCMT, Gemini and VLASS images | TAP | `unified` | none | **not confirmed** |

### Notes

- **ASTRON Virtual Observatory**: LoTSS DR3 mosaics are redirected to the SURF Data Repository, Apertif files to alta.astron.nl.
- **LOFAR Long Term Archive**: Data are on tape and must be staged first. ASTRON asks for no more than four parallel transfers.
- **Apertif (ALTA)**: Raw visibilities and most time-domain pointings are on tape; the ASTRON help desk stages them.
- **NRAO Archive**: The ObsCore table is tap_schema.obscore. Data requests are made in the portal and delivered by e-mail.
- **Australia Telescope Online Archive**: Being moved into CASDA, so this service may close.
- **MeerKAT archive**: No TAP service was found. Search in the portal, copy the tokenised link, and open it with katdal.
- **GMRT Online Archive**: Web portal only. TGSS ADR images made from GMRT data are in the ASTRON VO.
- **e-MERLIN archive**: Web portal only.
- **HEASARC**: One table per mission, for example chanmaster and xmmmaster.

## ASTRON VO collections

Use the key with `achird-radio catalog KEY TARGET` or `astron_vo.catalog`.

| Key | Survey | Frequency (MHz) | Beam (arcsec) |
|---|---|---|---|
| `lotss_dr3` | LoTSS DR3 | 144 | 6 |
| `lotss_dr2` | LoTSS DR2 | 144 | 6 |
| `lotss_dr1` | LoTSS DR1 raw radio catalogue (HETDEX field) | 144 | 6 |
| `lotss_dr1_xmatch` | LoTSS DR1 with optical identifications | 144 | 6 |
| `lolss` | LoLSS preliminary release (HETDEX field) | 54 | 47 |
| `tgssadr` | TGSS ADR | 147.5 | 25 |
| `msss` | MSSS images | 135 | 120 |
| `msss_mvf` | MSSS Verification Field | 135 | 108 |
| `lbcs` | LBCS long-baseline calibrators | 144 | 1 |
| `apertif_dr1` | Apertif imaging DR1 | 1355 | 12 |
| `apertif_dr2` | Apertif imaging DR2 | 1355 | 12 |
| `apertif_bootes` | Apertif mosaic of the Boötes field | 1400 | 23 |
| `apertif_elais` | Apertif mosaic of the ELAIS-N1 field | 1400 | 18 |
| `apertif_lockman` | Apertif mosaic of the Lockman Hole | 1400 | 15 |
| `sauron` | SAURON WSRT HI survey, integrated HI | 1420.4 | 30 |

## LOFAR survey releases

| Key | Release | Frequency (MHz) | Resolution (arcsec) | Cutouts | Reference |
|---|---|---|---|---|---|
| `lotss_dr3` | [LoTSS DR3](https://lofar-surveys.org/dr3_release.html) | 120 to 168 | 6, 20 | yes | Shimwell et al. 2026, doi:10.1051/0004-6361/202557749 |
| `lotss_dr2` | [LoTSS DR2](https://lofar-surveys.org/dr2_release.html) | 120 to 168 | 6, 20 | yes | Shimwell et al. 2022, A&A 659, A1 |
| `lotss_dr1` | [LoTSS DR1](https://lofar-surveys.org/releases.html) | 120 to 168 | 6 | no | Shimwell et al. 2019, A&A 622, A1 |
| `deep_dr1` | [LoTSS Deep Fields DR1](https://lofar-surveys.org/deepfields.html) | 115 to 177 | 6 | no | Tasse et al. 2021; Sabater et al. 2021, A&A 648 |
| `deep_dr2` | [LoTSS Deep Fields DR2](https://lofar-surveys.org/deepfields_dr2.html) | 115 to 177 | 6 | no |  |
| `hr_en1` | [LoTSS-HR ELAIS-N1 (international baselines)](https://lofar-surveys.org/hd-en1.html) | 120 to 168 | 0.36, 0.58, 1 | no | de Jong et al. 2024 |
| `hr_bootes` | [LoTSS-HR Boötes (international baselines)](https://lofar-surveys.org/hd-bootes.html) | 120 to 168 | 0.3, 0.6 | no |  |
| `lolss` | [LoLSS](https://lofar-surveys.org/releases.html) | 42 to 66 | 15, 47 | no | de Gasperin et al. 2021, 2023 |
| `lolss_bootes` | [LBA Boötes deep field](https://lofar-surveys.org/deepfields_lba_bootes.html) | 34 to 75 | 15 | no | Williams et al. 2021 |
| `lodess` | [LoDeSS decametre survey](https://lofar-surveys.org/releases.html) | 14 to 30 | 45 | no | Groeneveld et al. 2024 |

## Logins

| Service | How |
|---|---|
| LOFAR staging | `STAGEIT_API_TOKEN`, or `api_token=...` in `~/.stagingrc` |
| LOFAR download | macaroon file from the staging message |
| MAST proprietary data | `MAST_API_TOKEN` |
| CASDA | user name as an argument; the password is asked for and kept in the system keyring by astroquery |
| ESO, ALMA proprietary data | log in with astroquery and pass the client object |

Tokens are never written to logs, run records or file names. They are sent only to the hosts of their own archive, also after a redirect.

## Cache

Query results are kept in `~/.cache/achird-radio` (change it with `ACHIRD_RADIO_CACHE_DIR`), with the query and its date. Pass `refresh=True` to a query to ask again.

## Downloads

Downloads resume after an interruption, check sizes and checksums where the archive gives them, and refuse hosts that do not belong to the archive. Each archive has its own limit on parallel transfers.
