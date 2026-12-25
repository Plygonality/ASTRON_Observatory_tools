# ACHIRD repository audit (Phase 1)

Audit date: 2026-12-12. Performed by an AI coding agent (Claude Code) for the
project owner and research lead, Emil van Dam (GitHub: Plygonality). Every
"verified" statement below was checked by reading the code or by running a
command in a Linux container (CPython 3.13.18). Nothing here was run on
Windows.

## 1. Repositories and commits inspected

| Repository | Commit (HEAD of `main`) | Package / version | Branches |
| --- | --- | --- | --- |
| [Plygonality/NGRST-Discovery-Toolkit](https://github.com/Plygonality/NGRST-Discovery-Toolkit) (private) | `05c27c1` | `ngrst` 0.2.1 | `main` only |
| [Plygonality/RomanRecover](https://github.com/Plygonality/RomanRecover) | `1e3368c` | `romanrecoverer` 0.1.0 | `main` only |
| [Plygonality/RomanArtifactLens](https://github.com/Plygonality/RomanArtifactLens) | `049c1ce` | `romanartifactlens` 0.1.0 | `main` only |

NGRST already contained an ecosystem audit (`docs/ECOSYSTEM_AUDIT.md`,
written against `ngrst` 0.2.0 on 2026-12-07) and an architecture proposal
(`docs/ECOSYSTEM_ARCHITECTURE.md`). This audit re-verifies those findings
against the current code instead of copying them. Finding identifiers (A-xx,
B-xx, C-xx, D-xx, E-xx) are reused from that document so the two can be read
side by side.

## 2. Test execution (actual outcomes)

Each repository was installed into its own virtual environment with
`pip install -e ".[extras]"` and tested with `python -m pytest`.

| Repository | Extras installed | Result |
| --- | --- | --- |
| NGRST 0.2.1 | `dev` (exact pins: numpy 2.5.3, astropy 8.0.1, photutils 3.0.0, roman-datamodels 1.2.0, ...) | **64 passed** in 37 s |
| RomanRecover 0.1.0 | `dev,science` | **25 passed, 1 skipped** (skip: `ngrst-discover is not installed`) |
| RomanRecover 0.1.0 + `ngrst` installed | `dev,science` | **26 passed** |
| RomanArtifactLens 0.1.0 | `dev,roman` | **23 passed, 1 skipped** (skip: STScI tutorial L2 file not on disk) |

The skipped ArtifactLens test needs a ~100 MB STScI tutorial file that is not
redistributable in CI. It was not run in this audit.

## 3. Architecture of each repository (verified)

### 3.1 NGRST-Discovery-Toolkit (`src/ngrst/`)

Linear pipeline driven by `cli.run_pipeline`:
`io.load_image` → `background.subtract_background` (photutils `Background2D`,
DQ policy) → `detect.detect_objects` (Gaussian-smoothed threshold, photutils
`detect_sources` + `deblend_sources`) → optional source-masked background
refinement → `detect.build_catalog` (photutils `SourceCatalog`, segment SNR) →
`score.score_anomalies` (per-image Isolation Forest on 5 morphology features)
→ `crossmatch.attach_radec` / `classify_known` (offline CSV only) →
`export` (CSV, JSON run record, PNG cutouts).

Capabilities claimed in the mandate, checked one by one:

| Capability | Status in 0.2.1 |
| --- | --- |
| Roman ASDF ingestion | Implemented. `roman_datamodels.open` only; `ImageModel` → L2, `MosaicModel` → L3, ramps and guide windows rejected. File hash checked before and after open. |
| Synthetic NPZ ingestion | Implemented (`data`, optional `dq`, `err`). |
| Image validation | Implemented (2-D, finite pixels, plane shape checks). |
| Background subtraction + refinement | Implemented. |
| Source detection | Implemented (single configuration; see A-09). |
| SNR estimation | Implemented with two named estimators (`uncorrelated_err_rss`, `background_rms_approximation`). |
| Catalogue generation | Implemented (CSV). |
| Anomaly scoring | Implemented (Isolation Forest, within-image rank). |
| WCS coordinates | Implemented (`pixel_to_world` / `all_pix2world`). |
| Offline cross-matching | Implemented, nearest neighbour only (A-11). |
| CSV export, JSON run manifest, candidate PNGs | Implemented. |

Dependency claims (NumPy, SciPy, pandas, Matplotlib, scikit-learn, Astropy,
Astroquery, photutils, scikit-image, ASDF, roman-datamodels) were checked in
`pyproject.toml`. **Astroquery and scikit-image are declared but never
imported** by `src/ngrst` (verified with `grep`; astroquery appears only in the
version list in `export.py`). The setup guide uses astroquery's
`MastMissions(mission="roman")` interactively for downloads, so astroquery is
a user-workflow dependency, not a pipeline dependency. scikit-image is unused.

### 3.2 RomanRecover (`src/romanrecoverer/`)

Catalogue-level injection/recovery evaluator. `catalogs` (column resolution,
sidecars) → `eligibility` (mask and edge cuts) → `match` (one-to-one Hungarian
assignment with radius gate, ambiguity and blend flags) → `metrics`
(completeness with Wilson, Clopper–Pearson and bootstrap intervals; precision
only under an explicit assumption; photometry only when calibrated) →
`stratify` (completeness by truth properties) → `reports`/`plots`
(JSON, CSV, HTML, PNG). `inject.py` writes dimensionless Gaussian/exponential
scenes. `detector_adapters/` runs `ngrst-discover` or any command template via
`subprocess` without a shell, and pins a `romanisim` 0.15.0 L2 injection
contract that is never executed in tests.

### 3.3 RomanArtifactLens (`src/romanartifactlens/`)

Per-candidate evidence inspector. `io` (Roman ASDF via `roman_datamodels`
with memmap; declared synthetic NPZ) → `catalogs.ingest` → for each
candidate: `dq.regions` (circular aperture and annulus), `dq.decode` (bitwise
decomposition against the `roman_datamodels` pixel flag table or a dated
snapshot), `stats.background` (annulus), `stats.uncertainty` (err vs variance
budget consistency), `stats.morphology` (local segmentation),
`psf.evaluate` (NOT_EVALUATED by default; Gaussian toy; STPSF adapter) →
`evidence.evaluate` (coded evidence items `RAL-*`, overall review status) →
`reports` (JSON, CSV, ECSV, PNG, HTML).

## 4. Status of earlier findings against current code

| ID | Severity | Finding | Status 2026-12-12 |
| --- | --- | --- | --- |
| A-03 | CRITICAL | Failed `roman_datamodels.open` fell back to a generic ASDF reader | **Fixed** (commit `fc56440`). `RomanOpenError` is raised. |
| A-04 | CRITICAL | Missing DQ replaced by zeros | **Fixed** (`3ddf826`). `dq_status=ABSENT`. |
| A-05 | HIGH | Hash, level, unit, filter, detector dropped from run record | **Fixed**. `provenance_record` writes them. |
| A-06 | HIGH | `err` loaded and ignored | **Fixed** (`199e802`). SNR estimator is chosen and named. |
| A-07 | CRITICAL | Every nonzero DQ bit masked | **Fixed**. Default `EXCLUDE_DO_NOT_USE`. |
| A-08 | HIGH | No detections aborted the run | **Fixed**. Empty catalogue written. |
| A-09 | HIGH | One fixed 1.2 px kernel, not matched to any PSF | **Open.** ACHIRD derives the kernel from the instrument PSF when known. |
| A-10 | HIGH | Anomaly percentile is a within-image rank | **Open by design.** Documented; ACHIRD keeps it as a rank and adds an ensemble. |
| A-11 | HIGH | `known` is the only match vocabulary; many-to-one; no coverage | **Open.** ACHIRD replaces it (section 7). |
| A-12/A-13 | HIGH | No multi-band, time-domain, or catalogue service client | **Open.** |
| A-14 | HIGH | Full-frame float64 copies, no memmap | **Open.** |
| B-01 | CRITICAL | `romanrecoverer run --detector ngrst-discover` exits 2 (`point_scene.npz has no 'image' array`) | **Open, reproduced today.** |
| B-02 | HIGH | romanisim filter list has `K213`, not `F213` | **Open** (`schemas.py` line 68). |
| B-03 | HIGH | ngrst adapter cannot forward detection flags | **Open.** |
| B-04 | HIGH | Photometric recovery can never be computed for ngrst output | **Open.** ACHIRD injects in image units and measures in the same units, so the ratio is defined. |
| B-06 | LOW | Dead `pass` branch in `evaluate.py` | **Open** (line 213). |
| B-07 | MEDIUM | `real_data` is a caller-supplied label | **Open by design.** |
| C-01 | MEDIUM | `doctor` says toolkit returned HTTP 404 | **Open** (`doctor.py` line 48). |
| C-02 | HIGH | Three incompatible NPZ layouts | **Open.** |
| C-03 | HIGH | One-pixel morphology heuristic flags undersampled stars | **Open** (`morphology.py` lines 98–105). |
| C-04 | MEDIUM | `observatory_product` is constant `False` | **Open.** |
| C-05 | MEDIUM | Reference-file DQ bits (e.g. `LOW_QE`) force review | **Open.** |
| D-01 | HIGH | `ngrst` and `romanartifactlens[roman]` not co-installable | **Fixed.** Installing `ngrst` 0.2.1 into the ArtifactLens environment succeeded today. |
| D-02 | MEDIUM | Exact pins in NGRST vs lower bounds elsewhere | **Open.** |
| E-01..E-06 | MEDIUM/LOW | Duplicated background, segmentation, matchers, column lists, generators, WCS helpers | **Open.** |
| G-02 | MEDIUM | Recover matcher builds a dense distance matrix | **Open.** |

## 5. Technical debt and incomplete features (new or restated)

1. Unused declared dependencies in NGRST (astroquery, scikit-image).
2. Three NPZ conventions (`data`, `image`, declared ArtifactLens NPZ) with no
   shared declaration of synthetic status.
3. Three provenance implementations (SHA-256 + versions) with different
   key names.
4. No repository has a Python API that accepts a non-Roman instrument. Every
   reader is Roman-or-synthetic.
5. No persistent candidate store. Candidate identity is the photutils `label`,
   which is unique only inside one run.
6. No FITS reader in NGRST or ArtifactLens. Recover reads a primary-HDU FITS
   image without WCS-aware metadata.
7. Windows was never exercised by any test.

## 6. Reusable components and telescope-specific assumptions

| Component | Origin | Reusable as | Telescope-specific part |
| --- | --- | --- | --- |
| Missing-is-missing loader rules, file hash before/after open | NGRST `io.py` | Shared `Observation` model and provenance | Roman level classification (`_classify_roman`), handbook unit notes |
| DQ policy machinery | NGRST `background.py`, ArtifactLens `dq/` | Instrument-agnostic `DQDictionary` with per-instrument tables | Roman pixel flag table; JWST and HST tables differ (HST bits do not share meanings with Roman bits) |
| Background2D + refinement, smoothed detection, SourceCatalog | NGRST | Shared detection engine | The 1.2 px kernel is not instrument-aware |
| Named SNR estimators | NGRST | Shared | None |
| Isolation Forest on morphology features | NGRST | One of several anomaly rankers | None, but it is per-image only |
| Hungarian one-to-one matcher, eligibility, Wilson/CP/bootstrap, precision policy, stratification | Recover | Shared validation statistics | None |
| Synthetic injection | Recover | Pattern only | Recover injects into a blank canvas; ACHIRD injects into the observation |
| romanisim L2 adapter | Recover | Stays Roman-specific | Entirely Roman |
| Evidence-code pattern, bitwise DQ decomposition, annulus background, err/variance consistency | ArtifactLens | Shared inspection framework | Roman flag table, L3 context semantics, STPSF |
| One-pixel morphology heuristic | ArtifactLens | **Not reused** | Replaced with a comparison against the instrument PSF FWHM |

## 7. Decisions taken from this audit

1. **Monorepo.** ACHIRD is one installable package (`achird`) with
   optional extras per observatory. The three existing repositories are
   left unchanged and functional. No history in them was rewritten.
2. **Code is ported, not imported.** The useful algorithms are copied into
   ACHIRD with attribution in each module docstring. Importing the three
   packages would carry the incompatible NPZ layouts (C-02) and NGRST's exact
   pins (D-02) into ACHIRD.
3. **Every finding marked "Open" with an ACHIRD note above is addressed in
   ACHIRD's code**, with a test: instrument-aware kernels (A-09), a match
   vocabulary with coverage and ambiguity (A-11), photometric recovery in
   image units (B-04), PSF-relative sharpness instead of the one-pixel rule
   (C-03), DQ bit categories so reference-file bits do not force review (C-05),
   a KD-tree pre-filter before the Hungarian solve (G-02), one declared
   synthetic format (C-02).
4. **Fixes to the legacy repositories are not pushed from this session.**
   This session has write access only to the ACHIRD repository. B-01, B-02,
   B-06 and C-01 remain open there and are listed for the owner.
