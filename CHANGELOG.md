# Changelog

All notable changes are listed here. Versions follow [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added
- `toolbox/`: the Radio Sky Toolbox, a separate package
  (`astron-public-data-toolbox` 0.1.0, command `apdt`),
  for radio interferometry and multi-wavelength archive data. It has its own
  README, changelog and lockfiles. The `astron` package does not depend on it.
- `download()` accepts `bearer_token` for archives that issue a credential per
  request. It is sent only to the host of the URL and is not recorded.
- An `allow_host` entry that starts with a dot allows every host below that
  domain.
- TAR files are recognised. They are refused unless `allowed_formats` lists them.

### Fixed
- Relative redirects are followed; before, they were refused as non-HTTPS.
- `macaroon` query parameters are removed from recorded URLs.

## [0.2.0] — 2026-12-23

### Added
- Transient Hunter (`astron.transient_hunter`), imported from the standalone
  transient-hunter 0.1.0 package with its MIT licence, README and Windows
  `setup.ps1`. Optional: extras `transient-hunter` and `transient-hunter-images`,
  command `hunter`. It writes TNS report drafts and never submits them.
- Its tests, plus tests that it contains no TNS submission call, explains a
  missing extra, and is not loaded by the `astron` command.

### Changed for the import
- The module `hunter` is now `astron.transient_hunter`. The command name,
  settings folder and database are unchanged.
- `hunter doctor`, `run` and `test-push` name the extra to install when a
  package is missing (exit code 2).
- `setup.ps1` installs from the ASTRON checkout and removes the standalone
  package from its own virtual environment first.
- Cutouts use ASTRON's `roman_datamodels` 1.2.x pin.

## [0.1.0] — 2026-12-12

First release of the ASTRON monorepo. Built with AI-assisted development
under the direction of Emil van Dam; see `docs/development_report.md`.

### Added
- Shared data model (`Observation`, `LightCurve`, `Spectrum1D`, `SpectralCube`)
  with read-only pixels, SHA-256 provenance and explicit data kinds
  (`OBSERVATION`, `UNVERIFIED`, `SIMULATION`, `SYNTHETIC`).
- Observatory adapters: Roman (L2/L3), JWST, Hubble (ACS/WFC3), Euclid
  (experimental), Rubin, TESS, ESO Phase 3, ALMA, generic FITS, synthetic.
- Instrument-specific DQ dictionaries with categories and masking policies.
- Image pipeline: background, PSF-matched detection with measured PSF,
  segmentation and aperture photometry with uncertainties, anomaly ranking
  (Isolation Forest + LOF + robust Mahalanobis) with explicit `rank_status`.
- Validation: one-to-one matching (KD-tree + Hungarian per component),
  Wilson/Clopper-Pearson intervals, injection-recovery, artefact inspection.
- Catalogue cross-matching (Gaia DR3, SIMBAD, Pan-STARRS1, 2MASS, AllWISE,
  unWISE, SDSS DR16, NVSS, FIRST, ROSAT 2RXS, custom VizieR, local tables)
  with uncertainty-scaled radii, proper motion, coverage and query-failure states.
- Multi-wavelength association with upper limits; two-epoch comparison.
- Time-domain (Lomb-Scargle, BLS, events) and spectroscopy (lines, cube moments).
- Persistent candidate catalogue (SQLite) with audited workflow and
  classification guards; nothing is ever deleted.
- Reports in Markdown, HTML, PDF, CSV, ECSV, FITS, JSON and PNG; dossiers.
- Archive search (MAST; ObsCore TAP experimental) and safe verified downloads.
- CLI (`astron ...`), offline demo, 99+ tests, CI on Linux/Windows/macOS.

### Fixed before release
- `-q`/`-v`/`--log-file` given before the command were ignored (shared argparse defaults).
- `astron validate` listed generic issues twice and reported INFO-only results as warnings.
- Candidate `selection_reason` was never stored (column name mismatch).
- Network failures printed a traceback; now a clean message and exit code 3.
- Clean-install bugs on Python 3.11 (missing scikit-image dependency; photutils 3.0 centroid errors).

### Legacy repositories
NGRST-Discovery-Toolkit, RomanRecover and RomanArtifactLens are unchanged;
their relevant code was ported. See `docs/REPOSITORY_AUDIT.md`.
