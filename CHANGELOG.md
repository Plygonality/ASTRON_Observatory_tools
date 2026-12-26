# Changelog

All notable changes are listed here. Versions follow [Semantic Versioning](https://semver.org/).

## [0.1.1] — 2026-12-26

ACHIRD and its sub tools now have one version number. Before, ACHIRD was 0.2.0
and Achird Radio 0.1.0, so this version is newer than 0.2.0 although its number
is lower. Later versions count up from here.

### Added
- Sub tools: Achird Radio runs as `achird radio` and Achird Transient Hunter as
  `achird hunter`. `achird --help` shows all commands by purpose, and
  `achird doctor` shows which sub tools are ready. The commands `achird-radio`,
  `apdt`, `hunter` and `astron` still work.
- One candidate database for all tools, by default `.achird/candidates.db` in
  the home folder. The setting `ACHIRD_DB` chooses another file.
- Achird Radio adds the transients, variables and pulses of the workflow
  `transient_timedomain`. `achird radio candidates` adds those of a finished run.
- Achird Transient Hunter adds the candidates that it reports, and what it
  learns about them later.
- `achird candidates add` puts selected rows of any catalogue in the database.
- `CandidateStore.add()`, `Find` and `from_table()` do the same from Python.
- Achird Transient Hunter measures its best candidates in the images of both
  dates. Those that did not change, and pieces of diffraction spikes, get the
  status `artefact`, without an alert.
- `achird candidates list` shows why each candidate was selected.

### Changed
- `achird discover` and `achird candidates` use the shared database when `--db`
  is not given. A database that an earlier version made in the current folder is
  still used.
- Candidates in simulated data go in a database in the output folder, unless
  `--db` is given.
- The extra `all` includes Achird Transient Hunter.
- Achird Transient Hunter no longer lowers the score of sources that Roman's
  catalogues call extended, which two thirds of them are. A source that is
  measured on both dates scores as high as one that appears or vanishes.
- `install_windows.ps1` is in the main folder and installs ACHIRD with both sub
  tools.
- The repository is now `Plygonality/ACHIRD_Skywatch`. Releases have tags such
  as `v0.1.1`.

### Fixed
- After the rename, the name `astron` counted as a person who may classify a
  candidate. No name of the software does.
- Achird Transient Hunter took a gap in a catalogue as proof that a source was
  gone. It now needs the source in every catalogue of the dates on which it is
  bright, and leaves out new sources that are too wide for a point source.
- A source that stays in place for weeks is no longer flagged as a possible
  Solar System object.
- A known star stays marked as a star in later cycles.
- The before and after images compare the two dates that the candidate is about.

## [0.2.0, second edition] — 2026-12-25

Released together with Achird Radio 0.1.0, whose changes are in
[its own changelog](toolbox/CHANGELOG.md).

### Changed
- ASTRON is now called ACHIRD: Archive Candidate Hunting, Inspection, Ranking
  and Detection. The package, the import name and the command are `achird`.
  Remove the package `astron-research` before you install `achird`.
- The command `astron` still works. `import astron` does not.
- Download records (`.astron.json`), candidate databases, the default file
  `astron_candidates.db` and the setting `ASTRON_CACHE_DIR` are still read. New
  files get the new name. Candidates that are in a database keep their
  designation (`ASTRON-CAND J...`); new ones start with `ACHIRD-CAND`.
- Catalogue queries are kept in `~/.achird/cache`, so they are made once more.

### Added
- `toolbox/`: Achird Radio, for radio interferometry and multi-wavelength
  archive data. It has its own README and lockfiles.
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
- Transient Hunter (`achird.transient_hunter`), imported from the standalone
  transient-hunter 0.1.0 package with its MIT licence, README and Windows
  `setup.ps1`. Optional: extras `transient-hunter` and `transient-hunter-images`,
  command `hunter`. It writes TNS report drafts and never submits them.
- Its tests, plus tests that it contains no TNS submission call, explains a
  missing extra, and is not loaded by the `achird` command.

### Changed for the import
- The module `hunter` is now `achird.transient_hunter`. The command name,
  settings folder and database are unchanged.
- `hunter doctor`, `run` and `test-push` name the extra to install when a
  package is missing (exit code 2).
- `setup.ps1` installs from the ACHIRD checkout and removes the standalone
  package from its own virtual environment first.
- Cutouts use ACHIRD's `roman_datamodels` 1.2.x pin.

## [0.1.0] — 2026-12-12

First release of the ACHIRD monorepo. Built with AI-assisted development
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
- CLI (`achird ...`), offline demo, 99+ tests, CI on Linux/Windows/macOS.

### Fixed before release
- `-q`/`-v`/`--log-file` given before the command were ignored (shared argparse defaults).
- `achird validate` listed generic issues twice and reported INFO-only results as warnings.
- Candidate `selection_reason` was never stored (column name mismatch).
- Network failures printed a traceback; now a clean message and exit code 3.
- Clean-install bugs on Python 3.11 (missing scikit-image dependency; photutils 3.0 centroid errors).

### Legacy repositories
NGRST-Discovery-Toolkit, RomanRecover and RomanArtifactLens are unchanged;
their relevant code was ported. See `docs/REPOSITORY_AUDIT.md`.
