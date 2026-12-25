# Changelog

Versions follow [Semantic Versioning](https://semver.org/). The toolbox has its own version number, separate from the `astron-research` package in the repository root.

## [0.1.0] — 2026-12-25

First release.

### Added
- Clients for 25 archives with one search table, checked downloads, LOFAR staging and a metadata cache.
- Calibration: SumThreshold flagging, averaging, gain solver per direction, flux scales, clock/TEC separation, H5parm, DP3 parsets.
- Imaging with WSClean or `tclean`, self-calibration, primary beams, mosaics, and a built-in imager based on ducc0.
- Source finding with PyBDSF or a built-in finder, completeness, spectral indices, matching.
- Spectral-line, polarisation, time-domain, multi-wavelength and statistics modules.
- Six Snakemake workflows with a synthetic mode that checks its results against known values.
- Windows: ready-made packages, an install script, and `apdt container` for the parts that need Linux.
- `apdt` command, eight notebooks, Docker and Apptainer recipes, uv and conda lockfiles.
- C++ kernels for flagging, solving, prediction, averaging, CLEAN, RM-CLEAN and dedispersion.
