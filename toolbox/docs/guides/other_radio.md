# How to analyse VLA, ALMA, MeerKAT, ASKAP and ATCA data

| Telescope | Search | Download | Format |
|---|---|---|---|
| VLA, VLBA | `radio.nrao_search` | Request in the NRAO portal; you get a link | SDM or MS |
| ALMA | `radio.alma_search`, `alma_mous`, `alma_files` | `radio.alma_download` | FITS products, ASDM |
| MeerKAT | SARAO portal | Tokenised link, `radio.meerkat_open` | katdal, `mvftoms.py` makes an MS |
| ASKAP | `radio.casda_search` | `radio.casda_download` with an OPAL account | FITS, MS |
| ATCA | `radio.atoa_search` | Portal with an OPAL account | RPFITS |
| GMRT, e-MERLIN | Portal | Portal | UVFITS, FITS-IDI |

`radio.visibilities_to_ms` converts UVFITS, FITS-IDI and ASDM to a Measurement Set. This needs CASA (`pip install casatools casatasks`, in its own environment).

## ALMA line cube

ALMA data are grouped by *member observing unit set* (MOUS): all executions of one setup. The archive delivers products per MOUS.

```python
from achird_radio.data_access import radio
t = radio.alma_search("NGC 3351", radius_deg=0.02, band=6)
print(radio.alma_mous(t))                         # one row per MOUS
files = radio.alma_files("uid://A001/X124a/X1cc") # single FITS files of one MOUS
```

```bash
achird-radio workflow run spectral_line_cube -w runs/ngc3351 -s mode=live -s data.alma_mous=uid://A001/X124a/X1cc \
  -s 'data.alma_pattern=NGC3351_sci.spw16.cube.*pbcor.fits$' \
  -s line.name=CO -s line.rest_freq_hz=230.538e9 -s line.r_j1=0.65 -s line.distance_mpc=10
```

`data.alma_pattern` picks one file, here the spectral window with the CO(2-1) line, and only that file is downloaded (22 MB). If it matches more files, the error lists them.

Use the cubes with `pbcor` in the name for fluxes. Pipeline cubes often have the continuum subtracted already: then set `processing.continuum_order=null`.

These cubes are several times noisier at the edge than in the middle. The workflow measures that pattern (`spectral.cube.noise_model`), so edge noise is not taken for gas. An interferometer also misses smooth emission, which makes the flux too low by an amount that its own data do not show. When a single-dish cube of the same line exists (for ALMA: the total-power product, `spw…I.sd.im.fits`), give it as `flux.single_dish`; the report then compares both.

## VLA HI cube

Calibrate with the NRAO pipeline, image with WSClean or `tclean`, and give the FITS cube to the workflow: `-s data.cube=cube.fits`. After Hanning smoothing neighbouring channels share noise; set `processing.noise_correlation=2`.

## MeerKAT and ASKAP

Both have pipelines whose products (CARACal, oxkat; ASKAPsoft in CASDA) go straight into source finding, the cube workflow or `radio_multiwavelength`. Check two things first: whether the image is corrected for the primary beam, and whether the beam changes between channels. `spectral.cube.to_common_beam` fixes the second.
