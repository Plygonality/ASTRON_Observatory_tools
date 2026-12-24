# Validation

Every number here was measured during development of version 0.1.0 on simulated data with known properties, or by comparison with an established program. The tests repeat these comparisons with limits, so a change that makes a result worse fails the test suite.

**Not validated:** no number here comes from real archive data. The routes through DP3, CASA and a GPU were not run.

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
| `lotss_catalogue` | median spectral index −0.753 with upper limits, −0.639 without, truth −0.73; counts within 2 % |
| `spectral_line_cube` | flux 31.3 ± 1.0 Jy km/s, truth 30.0; systemic velocity 1415 ± 4.5 km/s, truth 1420 |
| `faraday_tomography` | 7 of 7 polarised sources, no false ones; largest rotation-measure error 0.005 rad/m²; polarised fraction ratio 1.001 |
| `radio_multiwavelength` | identifications 98.7 % correct and 99 % complete; spectral index bias 0.002 |
| `transient_timedomain` | the variable, the transient and the pulse found, nothing false; flux scale aligned to 0.2 % after errors of 7 % |

## Known biases

- **LOFAR workflow, 2.5 % low fluxes.** Candidates are smearing by averaging (up to 7 % of the peak at the edge of the field), phase drift within a solution interval, and CLEAN. Their shares were not measured.
- **Faint sources are too bright.** Near the detection limit, noise peaks help sources over the threshold. Use sources above about 8σ for statistics.
- **Analytic flux errors.** The usual formulas (Condon 1997) were up to 30 % too small for elongated beams, so the finder propagates the errors through the correlated noise instead.
- **Masks for line cubes** lose the faintest emission. With too low a growth threshold they do the opposite: continuum subtraction and mask then drive each other, and the flux came out 14 to 27 % too high. The defaults avoid this.
- **Leakage per channel copies signal.** Correcting each channel by itself gave 2 false polarised sources at the rotation measure of a real, bright one. The workflow therefore fits a smooth function of frequency.

## Constants that need a check

The coefficients in `calibration/flux_scale.py` were entered without access to the papers. Perley & Butler 2017 for 3C 286 and 3C 295 was confirmed afterwards. The other rows and all of Scaife & Heald 2012 were not. The two scales agree within 10 % at 150 MHz. Compare them with the papers before you rely on absolute fluxes.

## Strategy for changes

1. Compare a new method with an independent one: another program, an analytic result, or a simulation that does not share its code.
2. Test the errors as well as the values. Values divided by their errors must scatter with a width of 1.
3. Give each workflow a truth and a check with a range that you can justify. A range chosen to make the check pass is worthless.
4. For releases, also process one public data set per workflow and compare with its publication.

Run the tests:

```bash
cd toolbox
pytest -n auto                              # everything that works offline
APDT_CONTAINER=docker:apdt:0.1.0 pytest     # includes the comparisons with WSClean
pytest -m live                              # contacts the archives
```
