# ASTRON public data toolbox (`apdt`)

Tools and complete workflows for public radio-telescope data, with the focus on LOFAR and Apertif/WSRT, and with NASA and ESA archives for other wavelengths.

| Part | What it does |
|---|---|
| `data_access` | Search and download from 25 archives: ASTRON VO, LOFAR LTA and surveys, Apertif, NRAO, ALMA, CASDA, ATCA, MeerKAT, MAST, ESO, HEASARC, Gaia, VizieR and more |
| `calibration` | Flagging, averaging, bandpass, gains per direction, flux scales, clock and TEC, H5parm, DP3 |
| `imaging` | WSClean and `tclean`, self-calibration, primary beams, mosaics, a built-in imager for checks |
| `source_finding` | PyBDSF and a built-in finder with one catalogue format, completeness, spectral indices |
| `spectral` | Continuum subtraction, masks, moments, position-velocity slices, line fits, stacking, HI and CO masses |
| `polarimetry` | RM synthesis, RM-CLEAN, QU fitting, leakage |
| `time_domain` | Variability, transients, single-pulse search in Apertif and other beam-formed data |
| `multiwavelength` | Astrometric registration, likelihood-ratio identification, forced photometry, spectra |
| `statistics` | Source counts, luminosity functions, upper limits, MCMC, bootstrap, classifiers with validation |
| `visualisation` | Publication figures, links to CARTA and DS9 |
| `workflows` | Six restartable Snakemake workflows, from archive to report |

Existing programs do the heavy work where good ones exist: WSClean, DP3, AOFlagger, PyBDSF, Astropy, ducc0. C++ fills the gaps.

## Install

You need Python 3.11 or later on Linux or macOS. Clone the repository, then run from its root:

```bash
pip install -e . -e "./toolbox[all]"
apdt doctor        # shows what works on this machine
```

For exactly the tested versions: `cd toolbox && uv sync --extra all`. For conda, see `environment.yml` and `conda-linux-64.lock`.

WSClean and AOFlagger are not Python packages. Use your system's version, or the container:

```bash
docker build -f toolbox/containers/Dockerfile -t apdt:0.1.0 .
export APDT_CONTAINER=docker:apdt:0.1.0        # apdt then runs WSClean in the container
```

On a cluster, build `toolbox/containers/apdt.def` with Apptainer and set `APDT_CONTAINER=apptainer:/path/apdt_0.1.0.sif`.

## First steps

Every workflow starts in synthetic mode: it simulates data with known properties and checks its own results against them. This needs no account and no download.

```bash
apdt workflow list
apdt workflow run lotss_catalogue -w runs/first      # about 10 seconds
```

Open `runs/first/report.md`. Then use real data:

```bash
apdt workflow run lotss_catalogue -w runs/cosmos -s mode=live -s 'field.target=[150.12,2.21]' -s field.radius_deg=1.0
```

| Workflow | From | To |
|---|---|---|
| `lofar_lta_continuum` | LOFAR visibilities in the LTA | Calibrated image, PyBDSF catalogue, completeness |
| `lotss_catalogue` | LoTSS catalogue and a 1.4 GHz survey | Source counts, spectral indices with upper limits |
| `spectral_line_cube` | Apertif, VLA, MeerKAT or ALMA cube | Moments, rotation, profile, mass |
| `faraday_tomography` | Stokes I, Q and U cubes | Rotation measures of polarised sources |
| `radio_multiwavelength` | Radio catalogue, optical catalogue, JWST or HST image | Counterparts, photometry, radio spectra, luminosities |
| `transient_timedomain` | Image series, beam-formed data | Variables, transient and burst candidates |

## Documentation

- [Architecture](docs/architecture.md): how the parts fit together, and the data formats between them
- [Data sources](docs/data_sources.md): every archive, its access method and its login
- [Workflows](docs/workflows.md): settings, restarts, clusters
- Guides: [LOFAR visibilities](docs/guides/lofar_visibilities.md), [LoTSS](docs/guides/lotss.md), [Apertif](docs/guides/apertif.md), [VLA, ALMA, MeerKAT and ASKAP](docs/guides/other_radio.md), [JWST and HST with radio data](docs/guides/multiwavelength.md)
- [Notebooks](notebooks/): seven worked examples with output
- [Validation](docs/validation.md): what was compared with what, and the measured differences
- [Performance](docs/performance.md): speed, memory and numerical precision
- [API](docs/api.md)

## Limits of version 0.1.0

- The archive clients are tested against simulated responses. [Data sources](docs/data_sources.md) shows which service addresses are confirmed. Check them all with `apdt archives --check`.
- The built-in calibration has no model of the LOFAR station beam. Images at full LoTSS depth and 6″ resolution need direction-dependent pipelines; the LOFAR guide names them.
- The DP3, CASA and GPU routes were not run during development, because those programs were not available.
- Results labelled *candidate* are not detections until someone has checked them.

## Licence and citation

MIT. See [CITATION.cff](CITATION.cff), and also cite the archives and programs that you used: each step's `*.run.json` lists them. The toolbox was developed with AI assistance under the direction of its author.
