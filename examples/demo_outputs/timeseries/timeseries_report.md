# ACHIRD time-series analysis: SYNTHETIC-LC-1

> ACHIRD outputs are preliminary computational results. An anomaly score is a ranking, not a probability of discovery. A missing catalogue counterpart is not proof of novelty. No candidate in this report is a confirmed discovery unless its classification says CONFIRMED_DISCOVERY and cites independent verification.

> **Note:** Data kind SYNTHETIC.

## Light curve

| Field | Value |
|---|---|
| observatory | SYNTHETIC-ACHIRD-TIMESERIES |
| target | SYNTHETIC-LC-1 |
| sector |  |
| band |  |
| n_cadences | 19440 |
| n_good | 19009 |
| time_format | BTJD |
| time_scale | TDB |
| flux_unit | e-/s |
| flux_column | PDCSAP_FLUX |
| data_kind | SYNTHETIC |

| Field | Value |
|---|---|
| n_cadences | 19440 |
| n_used | 19009 |
| quality_policy | DEFAULT |
| median_flux | 9999 |
| unit | e-/s |
| flux_column | PDCSAP_FLUX |
| method | running median |
| window_d | 1 |
| note | Signals longer than the window are removed from the detrended curve (not from the LS search). |

![Top: normalised flux and trend (events shaded). Middle: Lomb-Scargle periodogram. Bottom: detrended flux folded on the BLS period.](lightcurve.png)
*Top: normalised flux and trend (events shaded). Middle: Lomb-Scargle periodogram. Bottom: detrended flux folded on the BLS period.*

## Variability

| Field | Value |
|---|---|
| std | 0.001608 |
| robust_std | 0.001541 |
| amplitude_p95_p5 | 0.004757 |
| skewness | -0.01048 |
| von_neumann_eta | 0.5162 |
| reduced_chi2_constant | 4.049 |
| median_err | 0.0008 |
| excess_rms | 0.001395 |

## Lomb-Scargle

| period_d | power |
|---|---|
| 6.75 | 0.4452 |
| 3.176 | 0.02962 |
| 1.063 | 0.02442 |
| 0.5336 | 0.02255 |
| 1.588 | 0.02217 |

| Field | Value |
|---|---|
| best_period_d | 6.75 |
| power | 0.4452 |
| false_alarm_probability | 0 |
| fap_method | Baluev 2008 analytic (white-noise assumption) |
| semi_amplitude | 0.001518 |
| frequency_grid | [0.07408, 50, 13480] |

## Box least squares

| Field | Value |
|---|---|
| period_d | 3.2 |
| t0 | 3001 |
| duration_h | 3 |
| depth | 0.003713 |
| depth_err | 2.873e-05 |
| depth_snr | 129.2 |
| power | 129.2 |
| n_transits_with_data | 9 |
| odd_even_depth_difference_sigma | 1.109 |
| harmonic_delta_log_likelihood | -7942 |
| note | A box-shaped dip. Odd/even depth difference or a positive harmonic Δlog L argue for an eclipsing binary or variability; contamination by nearby stars is not assessed here. |
| status | COMPUTED |

## Events

| type | t_start | t_end | t_peak | n_points | duration_h | peak_amplitude | peak_sigma | mean_amplitude | on_bls_ephemeris |
|---|---|---|---|---|---|---|---|---|---|
| BRIGHTENING | 3015 | 3015 | 3015 | 28 | 1.133 | 0.0203 | 23.44 | 0.007674 | False |
| DIMMING | 3008 | 3008 | 3008 | 55 | 2.867 | -0.006026 | 6.957 | -0.003738 | True |
| DIMMING | 3001 | 3001 | 3001 | 61 | 2.8 | -0.005924 | 6.84 | -0.003922 | True |
| DIMMING | 3014 | 3014 | 3014 | 62 | 2.867 | -0.00592 | 6.836 | -0.003892 | True |
| DIMMING | 3017 | 3017 | 3017 | 55 | 2.833 | -0.005612 | 6.48 | -0.003736 | True |
| DIMMING | 3004 | 3005 | 3005 | 55 | 2.867 | -0.005599 | 6.465 | -0.003758 | True |
| DIMMING | 3011 | 3011 | 3011 | 59 | 2.833 | -0.00542 | 6.259 | -0.003906 | True |
| DIMMING | 3020 | 3021 | 3021 | 67 | 2.833 | -0.005416 | 6.254 | -0.004041 | True |
| DIMMING | 3027 | 3027 | 3027 | 47 | 2.8 | -0.005234 | 6.044 | -0.003632 | True |
| DIMMING | 3024 | 3024 | 3024 | 59 | 2.867 | -0.005148 | 5.944 | -0.003762 | True |

Periodicity, dips and brightenings are light-curve features. They require vetting (pixel-level centroid tests, contamination, systematics) before any astrophysical claim.

---
ACHIRD 0.2.0. ACHIRD is developed by Emil van Dam with AI-assisted software development. Generated reports are computational results, not peer-reviewed findings.
