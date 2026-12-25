# Getting started (10 minutes)

```bash
achird doctor
achird demo --out achird_demo
```

`achird demo` writes **synthetic** data and runs every module (≈ 20 s). Expected
results (these were the values when this was written; small differences between
library versions are normal):

| Output folder | What to check | Expected |
|---|---|---|
| `analysis_epoch1/report.html` | candidates and cutouts | ≈ 400 sources, a handful of candidates; the planted cosmic ray, hot pixel and saturated star are flagged |
| `validation/` | completeness | ≈ 80 % overall, with a completeness-vs-flux curve |
| `epochs/` | epoch comparison | the planted transient as `NEW_IN_EPOCH2`, the brightened star as `VARIABLE` |
| `multiwavelength/` | band association | the infrared-only source detected in IR, with an optical upper limit |
| `timeseries/` | light curve | BLS period ≈ 3.20 d (planted 3.2 d), depth ≈ 0.0037 (planted 0.004), one flare |
| `spectrum/` | spectrum | Hα emission at ≈ 6563 Å, Na D absorption |
| `cube/` | moment maps | velocity field ≈ −12 … +13 km/s |
| `candidates.db`, `catalogue/`, `dossiers/` | candidate tracking | candidates registered and screened |
| `demo_summary.json` | everything above in one file | |

Next: run on your own file.

```bash
achird validate my_image_cal.fits
achird discover my_image_cal.fits --out runs/first --db my_candidates.db
```

Then follow [click-by-click guide parts D–G](click_by_click_guide.md#d-running-the-first-analysis).
