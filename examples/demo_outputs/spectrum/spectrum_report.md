# ASTRON spectrum analysis: SYNTHETIC-SPEC-1

> ASTRON outputs are preliminary computational results. An anomaly score is a ranking, not a probability of discovery. A missing catalogue counterpart is not proof of novelty. No candidate in this report is a confirmed discovery unless its classification says CONFIRMED_DISCOVERY and cites independent verification.

> **Note:** Data kind SYNTHETIC.

| Field | Value |
|---|---|
| observatory | SYNTHETIC-ASTRON-SPECTROGRAPH |
| instrument |  |
| target | SYNTHETIC-SPEC-1 |
| spectral_type | WAVELENGTH |
| spectral_unit | Angstrom |
| flux_unit | 1e-17 erg/s/cm2/Angstrom |
| n_channels | 3000 |
| data_kind | SYNTHETIC |

| Field | Value |
|---|---|
| method | iterative sigma-clipped running median |
| window_channels | 101 |
| noise | uncertainty array |
| threshold [sigma] | 5 |

![Spectrum with continuum; dotted lines mark detected features.](spectrum.png)
*Spectrum with continuum; dotted lines mark detected features.*

## Detected features

| type | centre | centre_err | fwhm | peak_snr | integrated_flux | integrated_flux_err | equivalent_width | identification_candidates | fit_status |
|---|---|---|---|---|---|---|---|---|---|
| EMISSION | 6563 | 0.07019 | 7.288 | 25.73 | 6.198 | 0.193 | -5.394 | Hα | CONVERGED |
| ABSORPTION | 5892 | 0.1711 | 5.871 | 9.808 | -1.838 | 0.1811 | 1.771 | Na D2, Na D1 | CONVERGED |

Identifications are wavelength coincidences with a rest-frame list at the assumed redshift z=0.0; they are hypotheses. Air wavelengths above 2000 Å (NIST ASD); match tolerance in observed frame.

Equivalent width convention: positive for absorption, negative for emission (spectral-axis units)

---
ASTRON 0.1.0. ASTRON is developed by Emil van Dam with AI-assisted software development. Generated reports are computational results, not peer-reviewed findings.
