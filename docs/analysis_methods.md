# Analysis methods

| Module | Input | Method | Main outputs |
|---|---|---|---|
| `processing.background` | image, mask | `Background2D` (sigma-clipped median, box ≈ 1/8 of the shorter side, 8–64 px), refined with sources masked; documented fallbacks | background, RMS map, `method` string |
| `processing.psf` | image, catalogue | FWHM from bright, isolated, unflagged, non-edge sources (median, MAD spread); falls back to the instrument reference value, labelled | `fwhm_px`, source of the value |
| `detection.sources` | background-subtracted image | Gaussian kernel at the PSF FWHM, threshold n·σ (default 3), min. pixels ½ PSF core area, deblending | segmentation map |
| `photometry.catalog` | segmentation | `SourceCatalog`: centroids, segment flux, aperture flux (r = FWHM), shape, Gini, concentration, SNR, errors; RA/Dec via WCS | `catalog` |
| `anomaly.ensemble` | catalogue features (log flux, log area, axis ratio, eccentricity, Gini, concentration, peak fraction, log FWHM/PSF) | Isolation Forest, LOF, MinCovDet Mahalanobis on standardised features; mean percentile rank; physical rule flags | `anomaly_rank`, `rank_status`, `rule_flags`, `selection_reasons` |
| `validation.inspection` | position | DQ, edge, uncertainty, background, sharpness, axis-aligned elongation, flat-top, PSF residual | evidence codes |
| `validation.injection` | image | inject PSF sources, re-run pipeline, Hungarian matching | completeness, accuracy, false positives |
| `crossmatch` | candidates | cone queries, uncertainty-scaled radius, proper motion, coverage, chance probability | statuses per catalogue |
| `multiwavelength.compare` | several results | sky association within the largest FWHM, forced aperture photometry and n-σ upper limits; epoch comparison at n-σ significance | association / change tables |
| `time_domain.analysis` | light curve | quality mask, running-median detrend, Lomb-Scargle (Baluev FAP), BLS (odd/even depth check, harmonics), event finding and merging, ephemeris tagging | periods, transits, flares/dips, metrics |
| `spectroscopy.analysis` | spectrum / cube | running-median continuum, peak finding at n-σ, Gaussian fits, EW, identification against an optical air-wavelength line list (± redshift); cube moments 0/1/2 with an n-σ mask | lines, moment maps |

Details and caveats are in each module's docstring.
