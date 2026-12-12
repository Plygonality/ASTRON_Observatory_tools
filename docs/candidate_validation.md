# Candidate validation

Validation in ASTRON answers two questions: **"is this detection likely an
artefact?"** (inspection) and **"how reliable is detection in this image at
all?"** (injection-recovery). Neither says a candidate is astrophysically real.

## 1. Artefact inspection (`astron.validation.inspection`)

Every candidate is checked at its position. Each check produces an evidence
code with a severity, the measured value and the threshold:

| Code | Severity | Fires when | Typical cause |
|---|---|---|---|
| `AST-OUTSIDE` | STRONG | position outside the image | bad coordinates |
| `AST-DQ-ABSENT` | INFO | no DQ plane | DQ checks impossible |
| `AST-DQ-CENTRE-EXCLUSION` | STRONG | an exclusion-category DQ bit (dead, saturated, do-not-use, …) at the centre pixel | detector defect |
| `AST-DQ-CENTRE-CONDITION` | MODERATE | a condition bit (cosmic ray / jump, outlier, …) at the centre | cosmic ray |
| `AST-DQ-CENTRE-UNDOCUMENTED` | MODERATE | centre flagged with bits not in the dictionary | unknown |
| `AST-DQ-APERTURE` | MODERATE | significant DQ bits inside the aperture | nearby defect |
| `AST-DQ-REFERENCE-ONLY` | INFO | only reference-pixel style bits | usually harmless |
| `AST-NONFINITE` | MODERATE/STRONG | NaN/Inf pixels near the candidate | gap, masked region |
| `AST-EDGE` | MODERATE | within 3 PSF FWHM of the edge | truncated source |
| `AST-UNCERTAINTY` / `-HIGH` | MODERATE | invalid uncertainty, or local σ > 3× the image median | bad region |
| `AST-BACKGROUND` | MODERATE | local background scatter > 2× global RMS | crowding, halo |
| `AST-SHARPER-THAN-PSF` | MODERATE | peak fraction > 2× PSF's, or FWHM < 0.6× PSF | cosmic ray, hot pixel |
| `AST-AXIS-ALIGNED-ELONGATION` | MODERATE | elongation > 3 within 5° of a detector axis | bad column, bleed, spike |
| `AST-DQ-REFERENCE-COINCIDENT` | MODERATE | reference flag at centre **and** sharper than PSF | hot pixel |
| `AST-FLAT-TOP` | STRONG | ≥ 4 of the 9 core pixels within 2 % of the peak, peak > 20σ | saturation |
| `AST-PSF-RESIDUAL` | INFO | residual > 60 % after a PSF fit (SNR ≥ 10) | resolved/blended — not an artefact by itself |

Verdict:
* `REVIEW_RECOMMENDED` + `artefact_evidence` = `STRONG` or `MODERATE` if any such evidence;
* `NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS` (`artefact_evidence` = `NONE`) otherwise;
* `INSUFFICIENT_EVIDENCE` when checks cannot run (e.g. outside the image).

"No flagged concerns" means only that *these* checks did not fire. Checks that
need data you do not have (DQ, uncertainty) are reported as not possible, never as passed.

### Tested behaviour (synthetic scene)

| Planted object | Result |
|---|---|
| cosmic ray | MODERATE (`AST-DQ-CENTRE-CONDITION`, `AST-SHARPER-THAN-PSF`) |
| hot pixel | MODERATE (`AST-SHARPER-THAN-PSF`, `AST-DQ-REFERENCE-COINCIDENT`) |
| star on bad column | MODERATE |
| saturated star | STRONG (DQ condition + `AST-FLAT-TOP`) |
| normal star | NONE |

## 2. Injection-recovery (`astron inject`)

Artificial point sources (pixel-integrated Gaussian at the measured FWHM, or
your PSF image with `--psf`) are added to a copy of the image at random
positions away from masked pixels and existing sources, over a flux range
spanning SNR `--snr-min`…`--snr-max`. The full pipeline is re-run with the
same settings. Reported:

* completeness overall and per flux bin, with Wilson and Clopper-Pearson 95 % intervals;
* flux at 50 % completeness (interpolated);
* positional accuracy (median offsets, RMS, at SNR ≥ 10) versus the reported errors;
* photometric accuracy (segment and aperture-corrected flux ratios at SNR ≥ 10);
* false positives: new detections not at injected positions, compared with the baseline run.

Demo result (synthetic epoch-1 image, 3 × 40 sources): 80 % overall
completeness (Wilson 0.68–0.88); 50 % completeness near 154 e⁻; segment flux ratio 0.994.
Values for real data depend on the image; measure them on each one.

Limitations: point sources only; a Gaussian PSF misses wings; injected sources
do not have the real noise correlation of resampled mosaics.

## 3. Workflow and evidence rules

| Step | Who | Required evidence |
|---|---|---|
| DETECTED → SCREENED | software or person | inspection or manual_review |
| SCREENED → VALIDATED | software only if inspection evidence is `NONE`; otherwise a person with `manual_review` | inspection / injection_recovery / manual_review |
| VALIDATED → CROSS_MATCHED | software or person | crossmatch |
| CROSS_MATCHED → INVESTIGATED | named person | any |
| INVESTIGATED → INDEPENDENTLY_REVIEWED | a person who has not acted on this candidate before | independent_review |
| → PUBLICATION_READY | person | — |
| any → REJECTED / INCONCLUSIVE | anyone, with a reason | — |

## 4. Scientific classes

`DETECTED_SIGNAL` → `TECHNICALLY_VALIDATED_CANDIDATE` → `KNOWN_ASTRONOMICAL_OBJECT`
→ `UNUSUAL_KNOWN_OBJECT` → `UNCATALOGUED_CANDIDATE` →
`POTENTIALLY_INTERESTING_ASTROPHYSICAL_CANDIDATE` → … → `CONFIRMED_DISCOVERY`.

* Synthetic or simulated data: at most `TECHNICALLY_VALIDATED_CANDIDATE`.
* `UNVERIFIED` data (no acquisition sidecar): at most `POTENTIALLY_INTERESTING_ASTROPHYSICAL_CANDIDATE`.
* Above `UNCATALOGUED_CANDIDATE`, or `UNUSUAL_KNOWN_OBJECT`: a named person.
* `UNCATALOGUED_CANDIDATE`: status ≥ VALIDATED, cited crossmatch evidence, at least one `NO_MATCH`, no `MATCHED`/`AMBIGUOUS`, and no `QUERY_FAILED`.
* `CONFIRMED_DISCOVERY`: `PUBLICATION_READY`, independent review, and `external_reference` evidence (e.g. a refereed paper or a spectroscopic classification report).
