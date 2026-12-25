# ACHIRD analysis: synthetic_field_epoch1.fits

> ACHIRD outputs are preliminary computational results. An anomaly score is a ranking, not a probability of discovery. A missing catalogue counterpart is not proof of novelty. No candidate in this report is a confirmed discovery unless its classification says CONFIRMED_DISCOVERY and cites independent verification.

> **Note:** Data kind SYNTHETIC: File declares itself synthetic. It is not a telescope observation.

## Observation

| Field | Value |
|---|---|
| observatory | SYNTHETIC-ACHIRD |
| instrument | SYNTH-IMAGER |
| detector |  |
| filter | SYN-V |
| product_level | SYNTHETIC |
| product_type | SYNTHETIC_IMAGE |
| observation_date | 2026-06-01T00:00:00 |
| exposure_time_s | 1000 |
| unit | electron |
| shape | [512, 512] |
| wcs_kind | FITS |
| data_kind | SYNTHETIC |

| Field | Value |
|---|---|
| file | synthetic_field_epoch1.fits |
| sha256 | c99e2b65caacc9885965205069afc996f2055bc117e10063bac0b7ecf318bb67 |
| adapter | synthetic |
| pixel scale [arcsec] | 0.1 |
| PSF FWHM used [px] | 2.544 |
| PSF source | MEASURED |
| DQ policy | DEFAULT[ACHIRD_SYNTHETIC_DQ: exclude ['DO_NOT_USE'] + unnamed bits] |
| masked pixels | 512 |

> **Note:** INFO: Synthetic data. Results are software demonstrations, not observations.

## Method

Background: photutils Background2D, sigma-clipped (3σ) median, std RMS; boxes with up to 50% masked pixels used; detected sources masked (refinement pass); box (64, 64). Detection: threshold 3.0σ on an image convolved with measured PSF (FWHM 2.5443896835443667 px), at least 3 connected pixels. SNR estimator: uncorrelated_err_rss. Anomaly ranking: ensemble.

Anomaly rank is a percentile among the sources in this image (100 = most unusual by the features used). It is a ranking for review priority, not a probability that anything is new.

## Results

| Field | Value |
|---|---|
| sources detected | 396 |
| candidates selected | 7 |
| median background RMS | 11.02 |

![Background-subtracted image, sources (blue), candidates (red, numbered), masked pixels (orange).](overview.png)
*Background-subtracted image, sources (blue), candidates (red, numbered), masked pixels (orange).*

## Candidates

| # | x_centroid | y_centroid | ra | dec | snr | segment_flux | aper_flux | fwhm_over_psf | elongation | anomaly_rank | rule_flags | selection_reasons | review_status | artefact_evidence | inspection_codes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 76.3 | 102 | 150.1 | 2.202 | 82.67 | 5468 | 5498 | 0.4263 | 2.023 | 99.8 | SHARPER_THAN_PSF | ENSEMBLE_RANK_99.8 | REVIEW_RECOMMENDED | MODERATE | AST-DQ-CENTRE-CONDITION;AST-SHARPER-THAN-PSF |
| 2 | 435.2 | 435 | 150.1 | 2.211 | 38.67 | 3029 | 2673 | 0.8171 | 1.135 | 99 | SHARPER_THAN_PSF | ENSEMBLE_RANK_99.0 | REVIEW_RECOMMENDED | MODERATE | AST-SHARPER-THAN-PSF;AST-DQ-REFERENCE-COINCIDENT |
| 3 | 279.8 | 152.7 | 150.1 | 2.203 | 22.26 | 1308 | 5169 | 0.783 | 2.777 | 98.8 | SHARPER_THAN_PSF;EDGE | ENSEMBLE_RANK_98.8 | REVIEW_RECOMMENDED | MODERATE | AST-DQ-APERTURE;AST-SHARPER-THAN-PSF |
| 4 | 153.7 | 358.5 | 150.1 | 2.209 | 126.2 | 4.082e+04 | 4763 | 8.565 | 8.548 | 97.7 | HIGHLY_ELONGATED;EXTENDED_LOW_SURFACE_BRIGHTNESS | ENSEMBLE_RANK_97.7;EXTENDED_LOW_SURFACE_BRIGHTNESS;HIGHLY_ELONGATED | NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS | NONE |  |
| 5 | 371.1 | 152.9 | 150.1 | 2.203 | 68.56 | 3.028e+04 | 278.5 | 9.651 | 1.142 | 97.11 | EXTENDED_LOW_SURFACE_BRIGHTNESS | ENSEMBLE_RANK_97.1;EXTENDED_LOW_SURFACE_BRIGHTNESS | NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS | NONE |  |
| 6 | 334 | 150.8 | 150.1 | 2.203 | 108.7 | 3.504e+04 | 8129 | 4.221 | 1.356 | 82.14 | EXTENDED_LOW_SURFACE_BRIGHTNESS | EXTENDED_LOW_SURFACE_BRIGHTNESS | NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS | NONE |  |
| 7 | 335.6 | 251.8 | 150.1 | 2.206 | 82.7 | 2.346e+04 | 4424 | 4.099 | 1.315 | 77.94 | EXTENDED_LOW_SURFACE_BRIGHTNESS | EXTENDED_LOW_SURFACE_BRIGHTNESS | NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS | NONE |  |

![Candidate #1: REVIEW_RECOMMENDED; artefact evidence MODERATE; Condition/reliability DQ flag(s) at centre: COSMIC_RAY.; Peak pixel holds > 2× the flux fraction a PSF would: cosmic ray / hot pixel signature.](cutouts/cand_001.png)
*Candidate #1: REVIEW_RECOMMENDED; artefact evidence MODERATE; Condition/reliability DQ flag(s) at centre: COSMIC_RAY.; Peak pixel holds > 2× the flux fraction a PSF would: cosmic ray / hot pixel signature.*

![Candidate #2: REVIEW_RECOMMENDED; artefact evidence MODERATE; Peak pixel holds > 2× the flux fraction a PSF would: cosmic ray / hot pixel signature.; Detector-reference flag(s) HOT at the centre of a sharper-than-PSF source.](cutouts/cand_002.png)
*Candidate #2: REVIEW_RECOMMENDED; artefact evidence MODERATE; Peak pixel holds > 2× the flux fraction a PSF would: cosmic ray / hot pixel signature.; Detector-reference flag(s) HOT at the centre of a sharper-than-PSF source.*

![Candidate #3: REVIEW_RECOMMENDED; artefact evidence MODERATE; DQ flag(s) inside the aperture: DO_NOT_USE.; Peak pixel holds > 2× the flux fraction a PSF would: cosmic ray / hot pixel signature.](cutouts/cand_003.png)
*Candidate #3: REVIEW_RECOMMENDED; artefact evidence MODERATE; DQ flag(s) inside the aperture: DO_NOT_USE.; Peak pixel holds > 2× the flux fraction a PSF would: cosmic ray / hot pixel signature.*

![Candidate #4: NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS; artefact evidence NONE; ](cutouts/cand_004.png)
*Candidate #4: NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS; artefact evidence NONE; *

![Candidate #5: NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS; artefact evidence NONE; ](cutouts/cand_005.png)
*Candidate #5: NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS; artefact evidence NONE; *

![Candidate #6: NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS; artefact evidence NONE; ](cutouts/cand_006.png)
*Candidate #6: NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS; artefact evidence NONE; *

![Candidate #7: NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS; artefact evidence NONE; ](cutouts/cand_007.png)
*Candidate #7: NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS; artefact evidence NONE; *

## Limitations

• Detection completeness and photometric accuracy for this image are not known until an injection-recovery test is run ('achird inject').

• Catalogue cross-matching has not been performed in this report ('achird crossmatch').

• Artefact inspection covers the listed checks only; 'no flagged concerns' is not validation.

---
ACHIRD 0.2.0. ACHIRD is developed by Emil van Dam with AI-assisted software development. Generated reports are computational results, not peer-reviewed findings.
