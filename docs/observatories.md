# Supported observatories

Generated from each adapter's `describe()` (run `achird observatories` to see the
same information for your installed version). Status words:

* **FULLY_IMPLEMENTED** — all listed products are read with units, uncertainties, DQ,
  WCS and provenance, and are covered by tests.
* **PARTIALLY_IMPLEMENTED** — works for the listed products; known gaps are listed.
* **EXPERIMENTAL** — works on documented layouts; expect changes.

> **Important.** Every adapter was tested against files built to the mission's
> documented layout (or, for Roman, with `roman_datamodels` fake products), not
> against archive downloads. The development environment could not reach the archives.
> Please report any problems you find with real files.

| Adapter | Observatory | Status | Reads | Main limitations |
|---|---|---|---|---|
| `roman` | Nancy Grace Roman Space Telescope | FULLY_IMPLEMENTED (needs `[roman]`) | WFI L2 `_cal.asdf`, L3 `_coadd.asdf` | L1 ramps refused; no L3→L2 context joins; approximate reference PSF |
| `jwst` | James Webb Space Telescope | FULLY_IMPLEMENTED | `_cal`, `_crf`, `_i2d`, `_x1d`, `_s3d` FITS | FITS-WCS approximation instead of full GWCS; PSF table NIRCam/MIRI imaging only |
| `hubble` | Hubble Space Telescope | FULLY_IMPLEMENTED | ACS/WFC3 `_flt`, `_flc` (per chip), `_drz`, `_drc` | one chip per Observation; WHT not converted; no WFPC2/STIS/COS/NICMOS |
| `tess` | TESS | FULLY_IMPLEMENTED | SPOC/HLSP `_lc`, `_tp` / TESScut, `_ffic` | TPF light curve is a plain aperture sum; 21″ pixels blend |
| `rubin` | Vera C. Rubin Observatory | PARTIALLY_IMPLEMENTED | Exposure FITS (IMAGE/MASK/VARIANCE) | no Butler/RSP; no alert packets; stored PSF model not read |
| `eso` | European Southern Observatory | PARTIALLY_IMPLEMENTED | Phase 3 SCIENCE.SPECTRUM / IMAGE / CUBE | no DQ dictionaries; MUSE STAT not loaded |
| `alma` | ALMA | PARTIALLY_IMPLEMENTED | archive FITS continuum images and cubes | no visibilities; pbcor inferred from filename; per-channel beams not read |
| `euclid` | Euclid | EXPERIMENTAL | MER mosaics + RMS/FLAG; MEF frames | flag bits opaque until a verified dictionary exists |
| `generic_fits` | any | FULLY_IMPLEMENTED | any 2-D FITS image | no instrument knowledge |
| `synthetic` | ACHIRD test data | FULLY_IMPLEMENTED | ACHIRD synthetic files, legacy NPZ scenes | never observations |

## Data-quality dictionaries

Each instrument's DQ bits are interpreted from a named dictionary (Roman,
JWST, HST ACS/WFC3, Rubin mask planes from the file header, TESS QUALITY), with
every bit assigned a category (exclude, condition, reference-only). The same
bit value means different things for different instruments (for example,
value 16 is `GW_AFFECTED_DATA` for Roman but `OUTLIER` for JWST), so ACHIRD
never shares one interpretation across missions. Unknown bits are reported as
undocumented and are not silently treated as good.

## Archives

| Archive | Search | Download | Status |
|---|---|---|---|
| MAST (Roman, JWST, HST, TESS, …) | `achird search --archive mast` (astroquery) | `achird download` | IMPLEMENTED |
| ESO, ALMA, CADC, IRSA, HEASARC, Euclid | ObsCore TAP (`achird search --archive eso` …) | via `access_url`/DataLink | EXPERIMENTAL |
| Rubin RSP | — | — | PLANNED (download data yourself under your data rights) |

Proprietary data: set `MAST_API_TOKEN` (MAST) or `RUBIN_RSP_TOKEN` as
environment variables. ACHIRD never stores tokens, never writes them to logs
or manifests, and never tries to get around access controls.
