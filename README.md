# ACHIRD — Archive Candidate Hunting, Inspection, Ranking and Detection

**ACHIRD is open-source research software that searches public telescope data
for unusual sources. It finds and measures them, ranks them for review, tests
how reliable the detections are, compares them with catalogues and other
telescopes, and keeps an auditable record of every candidate from first
detection to final verdict.**

It is one tool, `achird`, with two sub tools for special purposes:

| Part | Command | Purpose |
|---|---|---|
| **ACHIRD** | `achird` | Images, light curves, spectra and cubes from Roman, JWST, Hubble, TESS and other observatories; the list of candidates |
| **[Achird Radio](toolbox/README.md)** | `achird radio` | Radio telescopes such as LOFAR, Apertif/WSRT, VLA and ALMA: downloads from 25 archives, calibration, imaging, and six complete workflows |
| **[Achird Transient Hunter](src/achird/transient_hunter/README.md)** | `achird hunter` | Watches Roman's public source catalogues by itself, for sources that appear, vanish or change |

All three put what they find in the same candidate database, and they share one
version number. `achird --help` shows every command by purpose.

ACHIRD (say *AY-churd*) is named after a double star in Cassiopeia. The
software was called ASTRON until December 2026, and the command `astron` still
works. It has no connection with ASTRON, the Netherlands Institute for Radio
Astronomy.

> **Scientific integrity statement.** ACHIRD produces *candidates for human
> investigation*, not discoveries. An anomaly rank is a review priority, not a
> probability that something is new. A missing catalogue counterpart is not
> proof of novelty. Synthetic and simulated data are labelled on every output
> and can never be promoted to discovery classes. See
> [docs/scientific_methodology.md](docs/scientific_methodology.md).

---

## Contents

1. [Project introduction](#1-project-introduction)
2. [What ACHIRD does](#2-what-achird-does)
3. [What it can investigate](#3-what-kinds-of-discoveries-achird-can-investigate)
4. [Supported observatories](#4-supported-observatories)
5. [Architecture overview](#5-architecture-overview)
6. [Major software components](#6-major-software-components)
7. [System requirements](#7-system-requirements)
8. [Installation](#8-installation)
9. [Dependencies](#9-dependency-installation)
10. [First run](#10-first-run)
11. [Basic commands](#11-basic-command-examples)
12. [Data acquisition](#12-data-acquisition)
13. [Analysis workflow](#13-analysis-workflow)
14. [Candidate validation](#14-candidate-validation)
15. [Candidate management](#15-candidate-management)
16. [Report generation](#16-report-generation)
17. [Python API](#17-python-api-examples)
18. [Output folders](#18-output-directory-structure)
19. [Troubleshooting](#19-troubleshooting)
20. [Scientific limitations](#20-scientific-limitations)
21. [Citation and attribution](#21-citation-and-attribution)
22. [Contributing](#22-contribution-instructions)
23. [Roadmap](#23-development-roadmap)

New to the command line or GitHub? Start with the
**[click-by-click guide](docs/click_by_click_guide.md)** (Windows first, with macOS/Linux notes).

---

## 1. Project introduction

Modern telescopes archive petabytes of calibrated images, light curves and
spectra. Each mission uses its own file layout, units, data-quality (DQ)
conventions and coordinate systems, which makes it slow to look at the same
patch of sky through several telescopes or to check whether an odd-looking
source is real.

ACHIRD joins three earlier Roman-focused projects by the same author
(NGRST-Discovery-Toolkit, RomanRecover and RomanArtifactLens; audited in
[docs/REPOSITORY_AUDIT.md](docs/REPOSITORY_AUDIT.md)) into one multi-observatory
framework. Their code was ported, tested and extended. The original
repositories are unchanged.

## 2. What ACHIRD does

| Step | What happens | Module |
|---|---|---|
| Acquire | Search MAST (and, experimentally, ObsCore archives); download with checksum, resume, read-only storage and a provenance record | `achird.acquisition` |
| Ingest | Read Roman, JWST, Hubble, Euclid, Rubin, TESS, ESO, ALMA or generic FITS into one data model; keep units, uncertainties, DQ flags, WCS and provenance | `achird.adapters`, `achird.models` |
| Measure | Background, PSF measurement, PSF-matched detection, segmentation and aperture photometry with uncertainties, morphology | `achird.processing`, `achird.detection`, `achird.photometry` |
| Rank | Ensemble anomaly ranking (Isolation Forest, LOF, robust Mahalanobis) plus physical rule flags | `achird.anomaly` |
| Validate | Injection-recovery completeness, positional and photometric accuracy, false positives; artefact inspection with evidence codes | `achird.validation` |
| Cross-match | Gaia, SIMBAD, Pan-STARRS, 2MASS, AllWISE, unWISE, SDSS, NVSS, FIRST, ROSAT, any VizieR table or local catalogue, with uncertainty-scaled radii, proper motion, coverage and failure states | `achird.crossmatch` |
| Compare | Multi-band association with upper limits; two-epoch change detection | `achird.multiwavelength` |
| Time series | Lomb-Scargle, box least squares, flares/dips, variability metrics | `achird.time_domain` |
| Spectra | Continuum, line detection and fitting, line identification, cube moment maps | `achird.spectroscopy` |
| Track | SQLite candidate catalogue with stable IDs, an enforced workflow, evidence and classification guards; nothing is deleted | `achird.candidates` |
| Report | Markdown, HTML, PDF, CSV, ECSV, FITS, JSON, PNG; per-candidate dossiers | `achird.reporting` |
| Radio | Calibration, imaging, line cubes, polarisation, variables, transients and bursts in radio data, matched with other wavelengths | `achird_radio` (`achird radio`) |
| Watch | Unattended search of new Roman catalogues, with checks against known objects, a dashboard and phone alerts | `achird.transient_hunter` (`achird hunter`) |

## 3. What kinds of discoveries ACHIRD can investigate

ACHIRD helps you *find and vet* things worth a closer look:

* **Transients and variables** — sources that appear, vanish or change between
  epochs; flares, eclipses and periodic signals in light curves.
* **Unusual morphologies** — arcs (possible gravitational lensing), very
  elongated or low-surface-brightness objects, sources sharper or broader than
  the PSF.
* **Uncatalogued sources** — detections without a counterpart in the queried
  catalogues *within their coverage and depth* (a reason to look, not a claim).
* **Multi-wavelength oddities** — objects seen in one band but not another,
  with proper upper limits.
* **Spectral features** — emission or absorption lines, kinematics in cubes.
* **Radio sources** — variable and transient sources, single pulses, unusual
  radio spectra, polarised sources, and radio sources without a counterpart.

Most candidates turn out to be artefacts or known objects. ACHIRD's job is to
make that elimination fast, documented and reproducible.

## 4. Supported observatories

Status is reported honestly; see [docs/observatories.md](docs/observatories.md) for details and limitations.

| Observatory | Products read | Status | Tested with |
|---|---|---|---|
| **Roman** (WFI) | L2 `_cal.asdf`, L3 `_coadd.asdf` (via `roman_datamodels`) | Implemented | `roman_datamodels` fake products |
| **JWST** | `_cal`, `_crf`, `_i2d` images; `_x1d` spectra; `_s3d` cubes | Implemented | files built to the documented layout |
| **Hubble** (ACS, WFC3) | `_flt`/`_flc` (per chip), `_drz`/`_drc` | Implemented | files built to the documented layout |
| **TESS** | SPOC/HLSP light curves, target pixel files, FFIs | Implemented | files built to the documented layout |
| **Rubin** | Science Pipelines Exposure FITS (IMAGE/MASK/VARIANCE) | Partial (no Butler/RSP access) | layout fixture |
| **ESO** | Phase 3 SDP spectra, images, cubes | Partial | layout fixture |
| **ALMA** | Archive FITS continuum images and cubes | Partial (no visibilities) | layout fixture |
| **Euclid** | MER mosaics + RMS/FLAG; multi-extension frames | Experimental | layout fixture |
| Generic FITS | any 2-D image with optional WCS | Implemented | synthetic |

For radio data, `achird radio` has its own [list of archives](toolbox/docs/data_sources.md)
and [measured accuracy](toolbox/docs/validation.md), partly on real data from LOFAR, Apertif and ALMA.

"Tested with layout fixtures" means files with the real extension names,
keywords and units, filled with synthetic pixels. **No adapter has yet been run
against archive downloads in CI**, because the development environment had no
access to the archives. Run `pytest -m live` (planned live tests) or the
[click-by-click guide, part C](docs/click_by_click_guide.md#c-obtaining-astronomical-data)
on real data and please report problems.

Archives: **MAST search and download implemented**; ESO, ALMA, CADC, IRSA,
HEASARC and Euclid via IVOA ObsCore TAP are **experimental**; Rubin RSP is **planned**.

## 5. Architecture overview

```mermaid
flowchart LR
    A[Archives<br/>MAST, ESO, ALMA ...] -->|achird download<br/>checksum + sidecar| B[(Raw data<br/>read-only)]
    B --> C{Adapter<br/>per observatory}
    C --> D[Observation / LightCurve /<br/>Spectrum1D / SpectralCube<br/>+ provenance, DQ, WCS, units]
    D --> E[Image pipeline<br/>background → detection →<br/>photometry → anomaly rank]
    D --> F[Time-domain]
    D --> G[Spectroscopy]
    E --> H[Validation<br/>inspection, injection-recovery]
    E --> I[Cross-match<br/>catalogues]
    E --> J[Multi-wavelength /<br/>multi-epoch]
    H & I & J --> K[(Candidate database<br/>SQLite, audited)]
    R[achird radio<br/>LOFAR, Apertif, ALMA ...] --> K
    T[achird hunter<br/>Roman catalogues] --> K
    K --> L[Reports & dossiers<br/>MD HTML PDF CSV ECSV FITS JSON]
```

Details: [docs/architecture.md](docs/architecture.md).

## 6. Major software components

| Package | Purpose |
|---|---|
| `achird.core` | errors, provenance and hashing, DQ dictionaries and masking, vocabularies, configuration |
| `achird.models` | `Observation`, `LightCurve`, `Spectrum1D`, `SpectralCube` |
| `achird.adapters` | one adapter per observatory + registry and auto-detection |
| `achird.processing`, `detection`, `photometry`, `anomaly` | the image pipeline (`achird.pipeline.analyze`) |
| `achird.validation` | matching, binomial statistics, injection-recovery, artefact inspection |
| `achird.crossmatch` | catalogue definitions, matching engine, query services with cache |
| `achird.multiwavelength` | band association, forced photometry, epoch comparison, difference images |
| `achird.time_domain`, `achird.spectroscopy` | light curves; spectra and cubes |
| `achird.candidates` | persistent catalogue, workflow, classification guards |
| `achird.reporting` | figures, document renderer (MD/HTML/PDF), report builders |
| `achird.acquisition` | archive search, verified downloads |
| `achird.cli`, `achird.workflows` | command line, end-to-end workflows and demo |
| `achird.tools` | the sub tools: which there are, and how `achird` starts them |
| `achird.transient_hunter` | Achird Transient Hunter |
| `achird_radio` (in `toolbox/`) | Achird Radio. A package of its own, because part of it is C++ |

**Achird Radio** starts with simulated data, so you can try it without an account
or a download: `achird radio workflow run lotss_catalogue -w runs/first`. See
[its README](toolbox/README.md).

**Achird Transient Hunter** checks what it finds against TNS, SIMBAD and Gaia
DR3, looks at the best finds in the images of both dates, builds a local
dashboard and sends a phone alert. It writes TNS report *drafts* and **never
submits them**: you review and submit yourself. Setup, scheduling and
limitations are in [its README](src/achird/transient_hunter/README.md).

## 7. System requirements

* **Python 3.11, 3.12 or 3.13** (64-bit). Tested on all three; Windows, macOS
  and Linux run in CI.
* 4 GB RAM is enough for the demo and single detector images; 16 GB or more
  for large mosaics (a 10k × 10k float32 image is 400 MB, and the pipeline
  holds several copies).
* About 1 GB disk for the software; archive data needs far more.
* Internet access only for archive search, download and catalogue queries.
  Everything else works offline.

## 8. Installation

```bash
git clone https://github.com/Plygonality/ACHIRD_Skywatch.git
cd ACHIRD_Skywatch
python -m venv .venv
```

Activate the environment:

| Shell | Command |
|---|---|
| Windows PowerShell / VS Code terminal | `.venv\Scripts\Activate.ps1` |
| Windows Command Prompt | `.venv\Scripts\activate.bat` |
| macOS / Linux | `source .venv/bin/activate` |

Then install ACHIRD with both sub tools:

```bash
python -m pip install --upgrade pip
python -m pip install -e ".[all]" -e "./toolbox[all]"
achird doctor                  # shows which parts are ready
```

Achird Radio is partly C++ and needs a compiler. On Windows you can do without:
the [release page](https://github.com/Plygonality/ACHIRD_Skywatch/releases) has
ready-made files, and `install_windows.ps1` installs everything in one go
(see [Achird Radio's README](toolbox/README.md#windows)). Without Achird Radio,
leave out the second `-e`.

Full instructions, including PowerShell execution-policy errors and Python
version conflicts: [docs/installation.md](docs/installation.md).

## 9. Dependency installation

Core (always installed): numpy, scipy, pandas, astropy, photutils, scikit-image,
scikit-learn, matplotlib, pyyaml.

| Extra | Adds | Needed for |
|---|---|---|
| `archives` | astroquery, requests, pyvo | searching and downloading, catalogue cross-matching |
| `roman` | roman_datamodels 1.2.x, asdf, gwcs | Roman ASDF files |
| `jwst` | stdatamodels | the official JWST DQ table (a documented snapshot is used otherwise) |
| `align` | reproject | difference images between different pixel grids |
| `transient-hunter` | astroquery, pyarrow, requests | `achird hunter` |
| `transient-hunter-images` | transient-hunter + roman + lz4, s3fs | `achird hunter`, with its check in the images |
| `all` | all of the above, without `jwst` | everything, including Achird Transient Hunter |
| `dev` | pytest, pytest-cov, ruff | development |

Example: `python -m pip install -e ".[archives,roman]"`.

## 10. First run

```bash
achird doctor          # checks Python, packages, write access (no network)
achird demo --out achird_demo
```

The demo makes a **synthetic** data set (clearly labelled: images, a light
curve, a spectrum and a radio-style cube) and runs every module on it in about
20 seconds. Open `achird_demo/analysis_epoch1/report.html` in a browser. The
expected results — the planted transient found as `NEW_IN_EPOCH2`, the planted
transit recovered at P ≈ 3.20 d, Hα identified — are listed in
[docs/getting_started.md](docs/getting_started.md).

## 11. Basic command examples

```bash
achird observatories                        # what each adapter reads, and its status
achird validate image_cal.fits              # problems before analysis
achird inspect image_cal.fits --provenance  # metadata ACHIRD reads
achird analyze image_cal.fits --out runs/img1
achird discover image_cal.fits --out runs/img1
achird inject image_cal.fits --out runs/img1_validation
achird compare epoch1.fits epoch2.fits --out runs/compare
achird compare opt.fits ir.fits --mode bands --out runs/bands
achird timeseries tess_lc.fits --out runs/lc
achird spectrum spectrum_x1d.fits --out runs/spec
achird crossmatch runs/img1/candidates.csv --out runs/xm --epoch 2023.5
achird radio workflow list                  # radio telescopes; every workflow can run on simulated data
achird radio workflow run lotss_catalogue -w runs/radio
achird hunter doctor                        # Roman catalogues; checks the services it needs
achird hunter run
achird candidates list                      # what all of them found
```

Every command has `--help`. Add `-v` for more detail or `-q` for less.

## 12. Data acquisition

```bash
achird search --ra 53.16 --dec -27.78 --radius 2 --missions JWST,HST --out found.csv
achird products 87602960 --out products.csv     # MAST obsid(s) from the search
achird download --products products.csv --dest data/raw
achird verify data/raw/*.fits
```

Downloads are HTTPS-only to known archive hosts, resumable, size- and
checksum-checked, format-checked, stored **read-only**, and get a
`<file>.achird.json` sidecar. Only files with a matching sidecar are labelled
`OBSERVATION`; anything else you open is `UNVERIFIED`. Proprietary products need
your own `MAST_API_TOKEN` environment variable; ACHIRD never bypasses access
controls. You can also download through the archive web portals
([guide part C](docs/click_by_click_guide.md#c-obtaining-astronomical-data)).

## 13. Analysis workflow

1. **Validate** the file (`achird validate`).
2. **Analyse** (`achird analyze` or `achird discover`): DQ mask → background →
   PSF measured from bright isolated stars → PSF-matched detection → photometry
   with uncertainties → anomaly ranking → candidate selection.
3. **Inspect** candidates (artefact evidence codes, cutouts).
4. **Validate** the detection itself (`achird inject`): completeness versus
   flux, 50 % limit, positional and photometric accuracy, false positives.
5. **Cross-match** (`achird crossmatch` or `discover --crossmatch`).
6. **Compare** other epochs and wavelengths (`achird compare`).
7. **Record** evidence and decisions (`achird candidates ...`).
8. **Report** (`achird candidates report`, dossiers).

## 14. Candidate validation

Artefact inspection reports evidence codes such as `AST-DQ-CENTRE-EXCLUSION`,
`AST-FLAT-TOP` (saturation), `AST-SHARPER-THAN-PSF` (cosmic ray / hot pixel),
`AST-AXIS-ALIGNED-ELONGATION` (bad column, bleed), `AST-EDGE`, with the measured
value and threshold. The verdict is `REVIEW_RECOMMENDED` (with `STRONG` or
`MODERATE` artefact evidence), `NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS`, or
`INSUFFICIENT_EVIDENCE` — never "real". Injection-recovery measures how
complete and accurate detection is in *that* image.
See [docs/candidate_validation.md](docs/candidate_validation.md).

## 15. Candidate management

Each candidate gets a stable ID (`AC-` + 12 hex digits from the file checksum
and position) and an internal designation (`ACHIRD-CAND Jhhmmss.ss±ddmmss.s`,
not an IAU name). Status moves through

`DETECTED → SCREENED → VALIDATED → CROSS_MATCHED → INVESTIGATED → INDEPENDENTLY_REVIEWED → PUBLICATION_READY`

(or `REJECTED` / `INCONCLUSIVE` at any point). Each step needs a reason and
the right kind of evidence; the later steps need a named person, and
independent review needs a *different* person. Scientific classes
(`KNOWN_ASTRONOMICAL_OBJECT`, `UNCATALOGUED_CANDIDATE`, …, `CONFIRMED_DISCOVERY`)
are guarded by evidence rules; synthetic and simulated data cannot get past
`TECHNICALLY_VALIDATED_CANDIDATE`. The database refuses deletions.

**One list for all tools.** These commands add candidates to it:

| Command | Adds |
|---|---|
| `achird discover` | unusual sources in an image |
| `achird radio workflow run transient_timedomain` | radio sources that appear or vary, and single pulses |
| `achird hunter run` | sources that appeared, vanished or changed in Roman's catalogues |
| `achird candidates add TABLE` | rows that you select from any catalogue, for example radio sources with a very steep spectrum |

The list is the file `.achird/candidates.db` in your home folder. Set `ACHIRD_DB`
to keep it somewhere else, or give a command `--db FILE` for a separate one.
Finds in simulated data stay out of it: they go in a database in the folder of
the run. A file `achird_candidates.db` in the current folder, which earlier
versions made there, is still used.

```bash
achird candidates list
achird candidates show AC-1CCB9E9D971B
achird candidates evidence AC-1CCB9E9D971B --kind manual_review --summary "Cutout looks stellar" --actor "Emil van Dam"
achird candidates set-status AC-1CCB9E9D971B VALIDATED --reason "Reviewed" --actor "Emil van Dam" --evidence 2 5
achird candidates set-status AC-1CCB9E9D971B REJECTED --reason "Cosmic ray" --actor "Emil van Dam"
achird candidates add runs/bootes/spectra/alpha.ecsv --where "alpha < -1.3" --reason "Very steep radio spectrum" --observatory LOFAR
```

## 16. Report generation

* `achird analyze` writes `report.md`, `report.html` (self-contained) and
  `report.pdf` with the overview image, candidate table and cutouts.
* `achird inject` → `validation_report.*` with the completeness curve.
* `achird timeseries`, `achird spectrum`, `achird crossmatch` → their own reports.
* `achird candidates report --out DIR` → catalogue in CSV, ECSV, FITS, JSON + report.
* `achird candidates dossier ID --out DIR` → one candidate's full history.

Every report repeats the scientific disclaimer, names the data kind, and
states the method and its limitations.

## 17. Python API examples

```python
import achird
from achird.pipeline import AnalysisConfig, analyze
from achird.validation.injection import InjectionConfig, run_injection_recovery
from achird.crossmatch import crossmatch
from achird.candidates import CandidateStore

obs = achird.open_dataset("jw01234001001_02101_00001_nrcb1_cal.fits")
print(obs.summary()["data_kind"], obs.unit, obs.pixel_scale_or_none())

result = analyze(obs, AnalysisConfig(threshold_sigma=3.0))
result.write("runs/jwst1")                      # catalogue, figures, reports
print(result.candidates[["ra", "dec", "snr", "anomaly_rank", "rule_flags"]])

completeness = run_injection_recovery(obs, InjectionConfig(n_trials=3), baseline=result)
print(completeness["overall"], completeness["flux_at_50pct_completeness"])

xm = crossmatch(result.candidates, ["gaia_dr3", "simbad"], obs_epoch=2023.5)   # network
store = CandidateStore("my_candidates.db")
ids = store.add_from_analysis(result)
```

A runnable version is in [examples/python_api.py](examples/python_api.py);
reference documentation in [docs/api.md](docs/api.md).

## 18. Output directory structure

```
runs/img1/
├── catalog.csv / .ecsv / .fits      every detected source (columns documented in run_record.json)
├── candidates.csv / .ecsv           selected candidates + inspection verdicts
├── inspection.json                  artefact evidence per candidate
├── run_record.json                  input checksum, settings, software versions, PSF, DQ policy
├── overview.png                     image with sources and numbered candidates
├── cutouts/cand_001.png ...         science / DQ / S/N panels
└── report.md / report.html / report.pdf
```

Raw data stays where you put it (read-only). ACHIRD refuses to write outputs
into the folder that holds the input file.

## 19. Troubleshooting

| Symptom | Fix |
|---|---|
| `achird` is not recognised | activate the virtual environment, or run `python -m achird.cli` |
| PowerShell: "running scripts is disabled" | `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`, or use Command Prompt |
| `OptionalDependencyError: ... pip install achird[archives]` | install the extra it names |
| `UnsupportedProductError: ... 'uncal' product` | download the calibrated product (`_cal`, `_i2d`, `_flt`, `_drz`, …) |
| `Access denied (403)` | proprietary data; set `MAST_API_TOKEN` if you are entitled, otherwise wait for public release |
| `content looks like HTML` | the archive returned an error page; retry or check the URL |
| Memory error on big mosaics | analyse a cutout, or use a machine with more RAM |

Full list: [docs/troubleshooting.md](docs/troubleshooting.md) · [FAQ](docs/faq.md).

## 20. Scientific limitations

* Detection, photometry and morphology are classical (segmentation + apertures),
  not PSF-fitting; crowded fields and blended sources are measured less well.
* The PSF is approximated by a Gaussian of the measured FWHM; real PSFs have
  wings and spikes. `achird inject --psf` accepts a model PSF image.
* SNR assumes uncorrelated noise; drizzled/resampled mosaics and radio images
  have correlated noise, flagged in `snr_caveat`.
* Anomaly ranks are relative to the sources in the same image.
* Catalogue matching is positional only; coverage footprints are approximate
  (declination limits) and depth differences are not modelled.
* Two-epoch comparisons do not PSF-match; moving objects and artefacts appear as changes.
* The Lomb-Scargle false-alarm probability assumes white noise.
* Adapters were validated against documented layouts, not yet against
  archive downloads in CI (Section 4).
* Euclid flag bits are treated as opaque until a verified dictionary is added.
* Two tools that find the same object give two candidates. `achird candidates list`
  shows both positions; ACHIRD does not merge them by itself.

The limits of [Achird Radio](toolbox/README.md#limits) and
[Achird Transient Hunter](src/achird/transient_hunter/README.md#what-it-does-not-do)
are in their own READMEs.

## 21. Citation and attribution

Cite ACHIRD with [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository"
button). Reports list the catalogues used; cite them (Gaia, SIMBAD, 2MASS, …)
and acknowledge the archives (MAST, ESO, ALMA, …) as their policies require.
ACHIRD builds on Astropy, photutils, astroquery, scikit-learn, NumPy, SciPy,
pandas and matplotlib — please cite them too.

## 22. Contribution instructions

See [CONTRIBUTING.md](CONTRIBUTING.md). Tests must run offline; new adapters
follow [docs/adding_an_observatory.md](docs/adding_an_observatory.md); no
contribution may present synthetic data as observations. Report security
issues privately ([SECURITY.md](SECURITY.md)). Code of conduct:
[CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md).

## 23. Development roadmap

| Status | Item |
|---|---|
| ✅ Done (0.1.0) | shared data model; 10 adapters; image pipeline; injection-recovery; inspection; cross-matching; multi-wavelength and epoch comparison; light curves; spectra and cubes; candidate catalogue; reports; MAST acquisition; CLI; CI |
| ✅ Done (0.1.1) | one tool with two sub tools, Achird Radio and Achird Transient Hunter, that share one candidate database and one version number |
| 🔜 Next | live tests against public MAST/ESO/ALMA products; full JWST GWCS via `stdatamodels`; Roman L3 context joins; PSF-fitting photometry option |
| 🧪 Experimental → stable | ObsCore archives (ESO, ALMA, CADC, IRSA, HEASARC, Euclid); verified Euclid flag dictionary |
| 📋 Planned | Rubin RSP/Butler access and alert streams; PSF-matched image differencing; SED fitting; optional local web GUI (evaluated, not started: the CLI and HTML reports cover current needs) |

---

ACHIRD © 2026 Emil van Dam · MIT License
