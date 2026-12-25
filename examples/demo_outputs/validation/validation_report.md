# ACHIRD injection-recovery: synthetic_field_epoch1.fits

> ACHIRD outputs are preliminary computational results. An anomaly score is a ranking, not a probability of discovery. A missing catalogue counterpart is not proof of novelty. No candidate in this report is a confirmed discovery unless its classification says CONFIRMED_DISCOVERY and cites independent verification.

> **Note:** Data kind SYNTHETIC: completeness applies to this file only.

## Settings

| Field | Value |
|---|---|
| fwhm_px | 2.544 |
| match_radius_px | 2.544 |
| flux_range | [84.45, 2111] |
| n_per_trial | 40 |
| n_trials | 2 |
| seed | 1234 |
| profile | pixel-integrated Gaussian at measured FWHM |
| poisson_noise_added | False |
| noise_note | No shot noise added for injected flux; completeness and photometric scatter are slightly optimistic at the bright end. |

## Overall

| Field | Value |
|---|---|
| recovered / injected | 65 / 80 |
| completeness | 0.8125 |
| Wilson 95% | [0.7134, 0.8829] |
| Clopper-Pearson 95% | [0.7097, 0.8911] |
| flux at 50% completeness | 137.8 |

![Completeness versus injected flux with Wilson 95% intervals.](completeness.png)
*Completeness versus injected flux with Wilson 95% intervals.*

## Completeness by flux bin

| recovered | eligible | completeness | status | wilson_95 | clopper_pearson_95 | flux_lo | flux_hi | snr_proxy_mid |
|---|---|---|---|---|---|---|---|---|
| 2 | 13 | 0.1538 | DEFINED | [0.04326, 0.4223] | [0.01921, 0.4545] | 84.45 | 126.3 | 2.446 |
| 7 | 11 | 0.6364 | DEFINED | [0.3538, 0.8483] | [0.3079, 0.8907] | 126.3 | 188.8 | 3.657 |
| 9 | 9 | 1 | DEFINED | [0.7009, 1] | [0.6637, 1] | 188.8 | 282.4 | 5.469 |
| 8 | 8 | 1 | DEFINED | [0.6756, 1] | [0.6306, 1] | 282.4 | 422.3 | 8.178 |
| 13 | 13 | 1 | DEFINED | [0.7719, 1] | [0.7529, 1] | 422.3 | 631.4 | 12.23 |
| 10 | 10 | 1 | DEFINED | [0.7225, 1] | [0.6915, 1] | 631.4 | 944.2 | 18.29 |
| 7 | 7 | 1 | DEFINED | [0.6457, 1] | [0.5904, 1] | 944.2 | 1412 | 27.34 |
| 9 | 9 | 1 | DEFINED | [0.7009, 1] | [0.6637, 1] | 1412 | 2111 | 40.89 |

## Positional accuracy (recovered injections)

| Field | Value |
|---|---|
| median_dx_px | 0.002622 |
| median_dy_px | -0.03503 |
| rms_separation_px | 0.5404 |
| median_separation_px | 0.2425 |
| rms_separation_px_snr_ge_10 | 0.2393 |
| median_reported_err_px | 0.1212 |

## Photometric accuracy

| Field | Value |
|---|---|
| subset | recovered injections with snr_proxy >= 10 |
| segment_flux_over_injected | {"median_ratio": 0.993800859596474, "p16": 0.903019010137539, "p84": 1.0716304391674494, "n": 39} |
| aperture_flux_corrected_over_injected | {"median_ratio": 0.9548998707799656, "p16": 0.906821113998984, "p84": 1.0098955803236391, "n": 39} |
| definition | Both quantities in the image unit; aperture flux divided by the analytic Gaussian enclosed fraction. |
| status | DEFINED |

## False positives

| Field | Value |
|---|---|
| per_trial | [1, 2] |
| assumption | Baseline subtraction: detections matching neither an injection nor a baseline detection. |
| note | Candidate false positives under that assumption, not proven spurious detections. |

## Limitations

• Completeness applies to point sources with this PSF; extended sources are less complete.

• Injections avoid existing sources, so crowding losses are not measured.

• Intervals assume independent Bernoulli trials.

• snr_proxy is the ideal PSF-fit SNR from the median background RMS, not a measured SNR.

---
ACHIRD 0.2.0. ACHIRD is developed by Emil van Dam with AI-assisted software development. Generated reports are computational results, not peer-reviewed findings.
