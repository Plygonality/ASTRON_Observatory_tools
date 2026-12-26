# Achird Radio (`achird radio`)

The sub tool of [ACHIRD](../README.md) for radio telescopes: tools and complete workflows for public data, with the focus on LOFAR and Apertif/WSRT, and with NASA and ESA archives for other wavelengths. What it finds goes in the same list of candidates as the finds of the rest of ACHIRD.

Achird (say *AY-churd*) is a double star in Cassiopeia. This part was first called *ASTRON public data toolbox*. Its first commands, `achird-radio` and `apdt`, still work. It has no connection with ASTRON, the Netherlands Institute for Radio Astronomy.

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

These steps install all of ACHIRD: `achird` with both sub tools, `achird radio` and `achird hunter`.

### Windows

You need 64-bit Python 3.11, 3.12 or 3.13 (`winget install Python.Python.3.12`). Get the repository with Git or as a ZIP file, open PowerShell in its folder, and run:

```powershell
powershell -ExecutionPolicy Bypass -File install_windows.ps1
.venv\Scripts\achird.exe radio workflow run lotss_catalogue -w runs\first
```

The script needs Microsoft's C++ compiler, and tells you how to install it. To do without, download the `achird_radio` file for your Python version from [Releases](https://github.com/Plygonality/ACHIRD_Skywatch/releases) (`cp312` means Python 3.12) and put it in `toolbox\dist` before you run the script. The release page also explains how to install without the repository.

Five of the six workflows and all notebooks except the third run on Windows itself. LOFAR visibilities, PyBDSF and WSClean have no Windows version and run in a Linux container. Install [Docker Desktop](https://www.docker.com/products/docker-desktop/), start it, and build the container once:

```powershell
docker build -f toolbox/containers/Dockerfile -t achird-radio:0.1.1 .
$env:ACHIRD_RADIO_CONTAINER = "docker:achird-radio:0.1.1"
.venv\Scripts\achird.exe radio container workflow run lofar_lta_continuum -w runs\lofar
```

`achird radio container` takes any `achird radio` command, without `achird radio` in front. The container sees the current folder, the folder of the candidate database, and files given with their full path. If PowerShell says that running scripts is disabled when you activate `.venv`, use `.venv\Scripts\achird.exe` as above; it needs no activation.

### Linux and macOS

You need Python 3.11 or later. Clone the repository, then run from its root:

```bash
pip install -e ".[all]" -e "./toolbox[all]"
achird radio doctor        # shows what works on this machine
```

On macOS and on Linux with an ARM processor this leaves out `python-casacore`, which has no ready-made package there. Everything works except reading and writing Measurement Sets. For those, use the container: `achird radio container workflow run lofar_lta_continuum`.

For exactly the tested versions: `cd toolbox && uv sync --extra all`. For conda, see `environment.yml` and `conda-linux-64.lock`.

WSClean and AOFlagger are not Python packages. Use your system's version, or the container:

```bash
docker build -f toolbox/containers/Dockerfile -t achird-radio:0.1.1 .
export ACHIRD_RADIO_CONTAINER=docker:achird-radio:0.1.1        # achird radio then runs WSClean in the container
```

On a cluster, build `toolbox/containers/achird-radio.def` with Apptainer and set `ACHIRD_RADIO_CONTAINER=apptainer:/path/achird-radio_0.1.1.sif`.

## First steps

Every workflow starts in synthetic mode: it simulates data with known properties and checks its own results against them. This needs no account and no download.

```bash
achird radio workflow list
achird radio workflow run lotss_catalogue -w runs/first      # about 10 seconds
```

Open `runs/first/report.md`. Then use real data, for example LOFAR and Apertif in the Boötes field:

```bash
achird radio workflow run lotss_catalogue -w runs/bootes -s mode=live -s 'field.target=[218.0,34.5]' -s field.radius_deg=1.5 \
  -s field.comparison=apertif_bootes -s field.comparison_limit_mjy=0.4 -s analysis.alpha_min_flux_mjy=3
```

| Workflow | From | To |
|---|---|---|
| `lofar_lta_continuum` | LOFAR visibilities in the LTA | Calibrated image, PyBDSF catalogue, completeness |
| `lotss_catalogue` | LoTSS catalogue and a 1.4 GHz survey | Source counts, spectral indices with upper limits |
| `spectral_line_cube` | Apertif, VLA, MeerKAT or ALMA cube | Moments, rotation, profile, mass |
| `faraday_tomography` | Stokes I, Q and U cubes | Rotation measures of polarised sources |
| `radio_multiwavelength` | Radio catalogue, optical catalogue, JWST or HST image | Counterparts, photometry, radio spectra, luminosities |
| `transient_timedomain` | Image series, beam-formed data | Variables, transient and burst candidates |

## Candidates

The workflow `transient_timedomain` searches for unusual things: sources in a single image of a series, sources that vary, and single pulses. After a run they are in ACHIRD's list of candidates:

```bash
achird radio workflow run transient_timedomain -w runs/bursts
achird candidates list                     # finds of all ACHIRD tools
achird radio candidates runs/bursts        # adds the finds of a run that finished earlier
```

The other workflows measure and make catalogues. Choose the unusual rows yourself, for example sources with a very steep spectrum:

```bash
achird candidates add runs/bootes/spectra/alpha.ecsv --where "alpha < -1.3" --reason "Very steep spectrum" --observatory LOFAR
```

- Every candidate starts as `DETECTED`. The checks of the run are stored with it, and a check that failed is shown as a flag. They do not validate a candidate.
- Finds in simulated data stay out of the list. They go in `achird_candidates.db` in the folder of the run.
- A pulse has no position in the list, because only the direction of the telescope is known.
- Nothing can be deleted from the list. A run with more than 200 finds is therefore not added unless you ask for it with `--all`, because so many point to interference or bad images. `--no-db` adds nothing, and `--db FILE` uses another list.

## What it can and cannot find

The toolbox detects, measures and compares. It does not decide that something is new: every unusual result is a *candidate*.

| Data | Possible candidates |
|---|---|
| Radio images and catalogues | Sources missing from other surveys, very steep or rising spectra |
| Spectral cubes | Gas clouds, rotation, unexpected lines |
| Q and U cubes | Polarised sources, structure in the magnetic field |
| Image series, beam-formed data | Variables, transients, pulses |
| Radio with optical, infrared or X-ray data | Radio sources without a counterpart or with unusual colours |

It has no methods for gravitational waves, neutrinos, cosmic rays, or raw X-ray and gamma-ray events, and it reduces no raw optical data: for space telescopes it uses the calibrated products. A signal of a kind that no method looks for stays unnoticed.

Most candidates have an ordinary explanation. [Notebook 8](notebooks/08_real_data.ipynb) shows this on a real LOFAR image: of 21 detections that are missing from the published catalogue, 13 are parts of known galaxies, and the other 8 are about as many as noise and artefacts produce.

## Documentation

- [Architecture](docs/architecture.md): how the parts fit together, and the data formats between them
- [Data sources](docs/data_sources.md): every archive, its access method and its login
- [Workflows](docs/workflows.md): settings, restarts, clusters
- Guides: [LOFAR visibilities](docs/guides/lofar_visibilities.md), [LoTSS](docs/guides/lotss.md), [Apertif](docs/guides/apertif.md), [VLA, ALMA, MeerKAT and ASKAP](docs/guides/other_radio.md), [JWST and HST with radio data](docs/guides/multiwavelength.md)
- [Notebooks](notebooks/): eight worked examples with output; the last one uses real LOFAR, Apertif and ALMA data
- [Validation](docs/validation.md): what was compared with what, and the measured differences
- [Performance](docs/performance.md): speed, memory and numerical precision
- [API](docs/api.md)

## Limits

- Five archives were tested with real queries and downloads: ASTRON VO, Apertif tables, LOFAR Surveys, ALMA and MAST. The clients for the others are tested against simulated responses only. [Data sources](docs/data_sources.md) shows the state of each. Check them with `achird radio archives --check`.
- The built-in calibration has no model of the LOFAR station beam. Images at full LoTSS depth and 6″ resolution need direction-dependent pipelines; the LOFAR guide names them.
- The DP3, CASA and GPU routes were not run during development, because those programs were not available.
- Results labelled *candidate* are not detections until someone has checked them.

## Licence and citation

MIT. See [CITATION.cff](../CITATION.cff), and also cite the archives and programs that you used: each step's `*.run.json` lists them. The toolbox was developed with AI assistance under the direction of its author.
