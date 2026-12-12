# Scientific methodology and integrity

## Principles

1. **Original data are immutable.** Read-only arrays; checksums before and after reading; outputs never go into the input folder.
2. **Every number has a source.** Pixel scale, PSF, units and uncertainties carry where they came from (`SourcedValue`); missing stays missing.
3. **Data kind is conservative.** `OBSERVATION` only with a matching acquisition record; otherwise `UNVERIFIED`; `SYNTHETIC`/`SIMULATION` always shown.
4. **Rankings are not probabilities.** `anomaly_rank` is a within-image percentile.
5. **Absence of evidence is reported as such.** `NO_MATCH`, `UPPER_LIMIT`, `NOT_COVERED`, `QUERY_FAILED` and `NOT_EVALUATED` are separate states.
6. **Reproducibility.** Fixed random seeds, settings and versions in `run_record.json`, input SHA-256, cached catalogue queries with their query metadata.
7. **People decide.** Software may screen, validate clean detections and record cross-matches; investigation, review and classification beyond the software ceiling need named people, and independent review needs a different person.

## Methods (summary)

| Stage | Method | Key reference |
|---|---|---|
| Background | `photutils.Background2D`, sigma-clipped median, source-masked refinement | Bertin & Arnouts 1996 (SExtractor approach) |
| PSF | FWHM from bright, isolated, unflagged sources (median), Gaussian model | — |
| Detection | Convolution with the PSF-matched Gaussian kernel, threshold n·σ, ≥ n_pixels, deblending | photutils |
| Photometry | Segment sums and circular apertures (r = FWHM) with propagated uncertainties | photutils |
| Anomalies | Isolation Forest, Local Outlier Factor, robust Mahalanobis (MinCovDet) → mean percentile rank | Liu+ 2008; Breunig+ 2000; Rousseeuw 1984 |
| Cross-match | uncertainty-scaled radius, proper-motion propagation, chance probability `1 − exp(−πr²ρ)` | — |
| Completeness intervals | Wilson; Clopper-Pearson | Wilson 1927; Clopper & Pearson 1934 |
| Periods | Lomb-Scargle with Baluev FAP; box least squares | VanderPlas 2018; Kovács+ 2002 |
| Spectra | running-median continuum, Gaussian line fits, equivalent widths | — |

## Known limitations

See [README §20](../README.md#20-scientific-limitations).

## Validation status of this software

* Unit and integration tests on synthetic scenes with known truth (`pytest`).
* Adapters tested on documented file layouts; **not yet on archive downloads**.
* No result from ASTRON has been scientifically validated against real observations yet; treat outputs accordingly.
