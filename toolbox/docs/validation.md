# Validation

Every number here was measured during development of version 0.1.0: on real public data with a published result, by comparison with an established program, or on simulated data with known properties. The tests repeat the last two kinds with limits, so a change that makes a result worse fails the test suite.

**Not validated:** calibration and imaging of real visibilities, polarisation cubes, and image series from a real telescope. The routes through DP3, CASA and a GPU were not run.

## Against published results, on real data

Measured in December 2026. [Notebook 8](../notebooks/08_real_data.ipynb) repeats most of this.

**LoTSS DR3 image** (30′ around 12ʰ00ᵐ +50°, 144 MHz) against the published catalogue of the same image, for 226 isolated sources:

| Published S/N | Sources | Built-in finder: found | peak ratio | total ratio | PyBDSF: found | peak ratio | total ratio |
|---|---|---|---|---|---|---|---|
| 5 to 7 | 92 | 86 | 0.999 | 0.975 | 67 | 1.012 | 0.997 |
| 7 to 10 | 43 | 42 | 0.982 | 0.969 | 42 | 1.012 | 0.971 |
| 10 to 20 | 46 | 45 | 0.991 | 1.010 | 45 | 1.004 | 0.999 |
| over 20 | 45 | 43 | 0.995 | 0.990 | 43 | 1.001 | 0.995 |

Positions agree within 0.01″ on average. PyBDSF finds fewer of the faintest sources. Its noise map is 6 % higher here; whether that is the whole cause was not investigated.

**ALMA cube of NGC 3351**, CO(2-1), `spectral_line_cube`:

| Quantity | Measured | Published ([Lang et al. 2020, quoted here](https://arxiv.org/abs/2401.14453)) |
|---|---|---|
| Systemic velocity | 779 ± 2 km/s | 775 ± 5 km/s |
| Position angle of the receding side | 202° | 193 ± 2° |

The error of the position angle is not estimated. This compact-array image has an 8″ beam and shows the bar region, where the gas does not move on circles.

**LoTSS DR3 with Apertif Boötes**, `lotss_catalogue`, 1.5° radius: 9697 sources. For 254 isolated sources above 3 mJy the median spectral index is −0.83 (−0.87 to −0.80, and ±0.04 from the flux scales). Offset between the surveys: 0.12″ and 0.11″. This has no published counterpart for the same sample, so it is a plausibility check only.

Real data also showed errors that the simulations had missed, and each now has a test: noise that rises towards the edge of an ALMA field was taken for gas, blurred LoTSS point sources were called resolved, and four Apertif HI cubes of one beam were not told apart.

The first of these passed the only check there was, with a flux of 1300 instead of 565 Jy km/s. The report now compares the noise in the outer and the inner third of the field, in units of the noise model. For this cube the ratio is 1.10 with the noise model of version 0.1.0, and 3.3 with one noise value per channel, which was the error. The accepted range is 0.85 to 1.15.

## Against established programs

| Quantity | Compared with | Difference |
|---|---|---|
| Predicted visibilities (C++) | Direct sum in NumPy | 6 × 10⁻¹⁴ relative |
| Predicted visibilities | WSClean 3.7 `-predict` | at most 3.6 × 10⁻⁷ Jy for 1.5 Jy of sources |
| Built-in dirty image | WSClean 3.7 dirty image | at most 7.5 × 10⁻⁴ of the peak |
| Built-in CLEAN with major cycles | WSClean 3.7, LOFAR workflow | noise 2.62 against 2.64 mJy/beam |
| Integrated fluxes of the built-in finder | PyBDSF 1.14 | within 2 % |

## Against known truth

| Step | Measured | Ideal |
|---|---|---|
| Gain solver, phase error at a signal-to-noise ratio typical for a calibrator (notebook 3) | reduced χ² 0.997 | 1 |
| Source fluxes and errors: scatter of (measured − true)/error | 0.94 to 1.00 | 1 |
| Rotation measure errors: actual scatter divided by estimate | 0.98 | 1 |
| Likelihood-ratio identifications: reliability | 0.99, estimated 0.99 | equal |
| Forced photometry of point sources: magnitude minus truth | 0.015 mag | 0.02 mag, from the light outside the aperture |
| Single-pulse search: recovered signal-to-noise ratio | 82 to 89 % | 100 % is not reachable with discrete trials |

## Workflows

| Workflow | Main results in synthetic mode |
|---|---|
| `lofar_lta_continuum` | 30 of 30 sources; flux ratio 0.975; position offset 0.14″ with a 120″ × 70″ beam |
| `lotss_catalogue` | median spectral index −0.753 with upper limits, −0.639 without, truth −0.73; counts 0.977 of the truth (0.984 on average over 8 simulated surveys) |
| `spectral_line_cube` | flux 31.5 ± 1.0 Jy km/s, truth 30.0; systemic velocity 1420 ± 3.3 km/s, truth 1420 |
| `faraday_tomography` | 7 of 7 polarised sources, no false ones; largest rotation-measure error 0.005 rad/m²; polarised fraction ratio 1.001 |
| `radio_multiwavelength` | identifications 98.7 % correct and 99 % complete; spectral index bias 0.002 |
| `transient_timedomain` | the variable, the transient and the pulse found, nothing false; flux scale aligned to 0.2 % after errors of 7 % |

## Known biases

- **LOFAR workflow, 2.5 % low fluxes.** Candidates are smearing by averaging (up to 7 % of the peak at the edge of the field), phase drift within a solution interval, and CLEAN. Their shares were not measured.
- **Faint sources are too bright.** Near the detection limit, noise peaks help sources over the threshold. Use sources above about 8σ for statistics.
- **Analytic flux errors.** The usual formulas (Condon 1997) were up to 30 % too small for elongated beams, so the finder propagates the errors through the correlated noise instead.
- **Masks for line cubes** lose the faintest emission. With too low a growth threshold they do the opposite: continuum subtraction and mask then drive each other, and the flux came out 14 to 27 % too high. The defaults avoid this.
- **Leakage per channel copies signal.** Correcting each channel by itself gave 2 false polarised sources at the rotation measure of a real, bright one. The workflow therefore fits a smooth function of frequency.

## Constants compared with their source

- **Flux scales** (`calibration/flux_scale.py`): all coefficients of Scaife & Heald 2012 and Perley & Butler 2017 were compared with the tables in the papers, and a test holds them to the printed values. The two scales agree within 10 % at 150 MHz.
- **Not confirmed**: the table and column names of TGSS, WENSS, VLSSr, RACS-low and GLEAM in VizieR (`data_access/catalogs.py`). VizieR was not reachable from the development machine. A wrong name gives an error that lists the real columns, not a wrong flux. `pytest -m live -k radio_surveys` checks them all.

## Strategy for changes

1. Compare a new method with an independent one: another program, an analytic result, or a simulation that does not share its code.
2. Test the errors as well as the values. Values divided by their errors must scatter with a width of 1.
3. Give each workflow a truth and a check with a range that you can justify. A range chosen to make the check pass is worthless.
4. Also process public data and compare with the publication. Simulations contain only the problems that you thought of.

Run the tests:

```bash
cd toolbox
pytest -n auto                              # everything that works offline
APDT_CONTAINER=docker:apdt:0.1.0 pytest     # includes the comparisons with WSClean
pytest -m live                              # contacts the archives
```
