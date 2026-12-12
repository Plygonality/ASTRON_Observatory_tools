# Understanding the astronomy behind ASTRON

Each concept below is tagged with how ASTRON obtains it:

* **MEASURED** — read directly from pixels or the file (with uncertainty where possible)
* **CALCULATED** — derived deterministically from measured values
* **INFERRED** — estimated with a model or assumption that could be wrong
* **CLASSIFIED** — a label assigned by rules, an algorithm or a person

| Concept | What it is | In ASTRON | Kind |
|---|---|---|---|
| **Right Ascension (RA)** | Sky "longitude", 0–360° (often written in hours: 24 h = 360°) | `ra` column, ICRS degrees | CALCULATED from pixel position + WCS |
| **Declination (Dec)** | Sky "latitude", −90° to +90° | `dec` column | CALCULATED |
| **WCS** (World Coordinate System) | The mathematical map from pixel (x, y) to sky (RA, Dec), stored in the file header (FITS) or as GWCS (Roman/JWST) | `obs.wcs`, `wcs_kind` | MEASURED (from the file; quality depends on the archive's astrometric calibration) |
| **Pixel scale** | Sky angle per pixel, e.g. JWST NIRCam short-wave 0.031″, Hubble WFC3/UVIS 0.04″, TESS 21″ | `pixel_scale_arcsec` (+ `source`) | CALCULATED from the WCS |
| **Angular separation** | Angle between two sky positions (great-circle) | cross-match `separation_arcsec` | CALCULATED |
| **Signal-to-noise ratio (SNR)** | Flux ÷ its uncertainty. SNR 5 ≈ a confident detection; SNR 3 has many false alarms in a big image | `snr`, with `snr_caveat` when noise is correlated or estimated | CALCULATED (assumes uncorrelated noise) |
| **Background subtraction** | Removing the smooth sky/detector level so only sources remain | `Background2D` mesh; the method used is recorded in `run_record.json` | INFERRED (a smooth model) |
| **Photometry** | Measuring brightness. *Segment* flux sums the pixels assigned to a source; *aperture* flux sums within a circle of radius ≈ PSF FWHM | `segment_flux`, `aper_flux` (+`_err`), in the file's units | MEASURED |
| **PSF** (point spread function) | How a point of light is spread by optics and the detector | measured from bright isolated stars; modelled as a Gaussian of that FWHM | INFERRED |
| **FWHM** | Full width at half maximum — the PSF's (or a source's) width | `fwhm`, `fwhm_over_psf` (1 ≈ point-like, <0.6 suspicious, ≫1 extended) | MEASURED |
| **Morphology** | Shape: elongation, concentration, Gini, ellipse axes | `elongation`, `concentration`, `gini`, … | MEASURED; labels such as `HIGHLY_ELONGATED` are CLASSIFIED |
| **Astrometric uncertainty** | How well a position is known | `x_err_px`, `y_err_px`, `pos_err_arcsec` (centroid error, or an approximation FWHM/(2.355·SNR) labelled in `pos_err_method`) | CALCULATED; does not include the WCS's own systematic error (added separately in cross-matching) |
| **Photometric uncertainty** | How well a flux is known | `*_flux_err` from the uncertainty plane | CALCULATED; excludes calibration (zero-point) uncertainty |
| **Data-quality (DQ) flags** | Per-pixel bit flags set by the mission pipeline: saturated, hot, cosmic ray, dead, … | DQ dictionaries per instrument; `dq_policy` chooses which bits mask pixels | MEASURED (as set by the mission); interpretation CLASSIFIED |
| **Cosmic rays** | Energetic particles hitting the detector: sharp, often single-pixel or streaks, in one exposure only | inspection codes `AST-SHARPER-THAN-PSF`, `AST-DQ-CENTRE-CONDITION` | CLASSIFIED |
| **Detector artefacts** | Hot pixels, bad columns, saturation bleed, persistence, diffraction spikes, ghosts | inspection codes `AST-AXIS-ALIGNED-ELONGATION`, `AST-FLAT-TOP`, `AST-EDGE`, … | CLASSIFIED (evidence, not proof) |
| **Cross-matching** | Finding catalogue objects near a position, within the combined uncertainties | `MATCHED` / `AMBIGUOUS` / `NO_MATCH` / `NOT_COVERED` / `QUERY_FAILED` + chance-coincidence probability | CALCULATED distances; statuses CLASSIFIED |
| **Proper motion** | A star's yearly movement across the sky (Gaia: mas/yr) | Gaia positions moved from epoch 2016.0 to your `--epoch` | CALCULATED (linear; parallax ignored) |
| **SED** (spectral energy distribution) | Brightness versus wavelength | multi-band table with fluxes and upper limits (`astron compare --mode bands`); no SED fitting | MEASURED per band; no model fitting yet |
| **Transients** | Sources that appear or vanish (supernovae, novae, flares, moving objects) | `NEW_IN_EPOCH2`, `ABSENT_IN_EPOCH2` | CLASSIFIED (two epochs, no PSF matching) |
| **Variability** | Brightness changing over time | `VARIABLE` between epochs; light-curve RMS, MAD, excess variance, Lomb-Scargle period, BLS transits, flares/dips | CALCULATED statistics; INFERRED periods |
| **Completeness** | Fraction of real sources of a given brightness that the pipeline finds | `astron inject` → completeness vs flux, with Wilson and Clopper-Pearson 95 % intervals | MEASURED by simulation, for that image only |
| **False positives** | Detections that are not real sources | injection run vs baseline; inspection evidence | CALCULATED estimate |
| **Anomaly scores** | How different a source's measurements are from the others in the same image (Isolation Forest, LOF, robust Mahalanobis → averaged percentile rank) | `anomaly_rank` 0–100, `rank_status` | CALCULATED; it is **not** a probability of being astrophysically new |
| **Injection-recovery** | Adding artificial sources of known flux and position and checking how many are found and how accurately | positional and photometric accuracy, 50 %-completeness flux | MEASURED (on synthetic injections into the real image) |

## Key cautions

1. **Uncatalogued ≠ new.** Catalogues have depth limits and coverage gaps,
   and services fail. Use `UNCATALOGUED_CANDIDATE` only with evidence (see
   [candidate_validation.md](candidate_validation.md)).
2. **A high anomaly rank usually means an artefact or a rare but known kind of object.**
3. **Non-detection is an upper limit, not absence.** Compare with the band's sensitivity.
4. **Synthetic data teach the software, not the sky.** They can never support a claim.
