# Changelog

From version 0.1.1 on, Achird Radio has the same version number as ACHIRD, and its changes are in the [changelog of ACHIRD](../CHANGELOG.md). This page keeps the history before that.

## [0.1.0] — 2026-12-25

First release. The files were replaced later on the same day, with the changes under *Fixed*. **Fluxes of spectral-line cubes changed**; other measured values did not.

The toolbox is now called **Achird Radio**. Its first name was ASTRON public data toolbox. The package and the command are `achird-radio`, and the import name is `achird_radio`. The command `apdt` and the settings that start with `APDT_` still work; `import apdt` does not. Query results are kept in `~/.cache/achird-radio`, so queries are made once more.

### Added
- Clients for 25 archives with one search table, checked downloads, LOFAR staging and a metadata cache.
- Calibration: SumThreshold flagging, averaging, gain solver per direction, flux scales, clock/TEC separation, H5parm, DP3 parsets.
- Imaging with WSClean or `tclean`, self-calibration, primary beams, mosaics, and a built-in imager based on ducc0.
- Source finding with PyBDSF or a built-in finder, completeness, spectral indices, matching.
- Spectral-line, polarisation, time-domain, multi-wavelength and statistics modules.
- Six Snakemake workflows with a synthetic mode that checks its results against known values.
- Windows: ready-made packages, an install script, and `achird-radio container` for the parts that need Linux.
- `achird-radio` command, eight notebooks, Docker and Apptainer recipes, uv and conda lockfiles.
- C++ kernels for flagging, solving, prediction, averaging, CLEAN, RM-CLEAN and dedispersion.

### Fixed
In the files that replaced the first upload:
- A check that could not run was left out of the report without a word, and the workflow then said "All checks passed". Such a check is now listed as *not run* with the reason, the result counts as incomplete, and the command ends with status 3.
- A workflow without any check counted as passed. This was the case for polarisation data and beam-formed data from a real telescope.
- Line cubes: negative artefacts around bright emission entered the continuum fit and shifted the background. In an ALMA cube of NGC 3351 the flux came out as 565 instead of 662 Jy km/s, almost all of it for this reason. Whole channels with emission are now left out of the fit when enough others remain.
- Line cubes: the noise model was too low at a steep edge, by 7 % in the outer tenth of a small ALMA field.
- Line cubes: the flux is corrected for the bias from choosing the area in the same data, and its error contains that choice. Both come from copies of the emission that are measured again.
- Line cubes: the check of the noise in line channels compared the median of *all* channels, so it could hardly fail. It now compares line channels with the others.
- New checks on real data: how well the noise model holds from the centre to the edge of a line cube; the sum outside the emission; the flux against a single-dish cube (`flux.single_dish`); noise and false detections at empty positions in polarisation cubes; identifications at random positions; and a burst search on time-reversed data, where everything found is false.
- The report of a line cube says that its position angle has no error estimate.
