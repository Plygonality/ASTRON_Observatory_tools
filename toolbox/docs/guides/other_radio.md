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
from apdt.data_access import radio
t = radio.alma_search("NGC 253", band=6)
print(radio.alma_mous(t))                         # one row per MOUS
files = radio.alma_files("uid://A001/X1465/X1d2") # products of one MOUS
```

```bash
apdt workflow run spectral_line_cube -w runs/co -s mode=live -s data.alma_mous=uid://A001/X1465/X1d2 \
  -s line.name=CO -s line.rest_freq_hz=230538000000 -s line.r_j1=0.7 -s line.distance_mpc=3.5
```

Use the cubes with `pbcor` in the name for fluxes. Pipeline cubes often have the continuum subtracted already: then set `processing.continuum_order=null`.

## VLA HI cube

Calibrate with the NRAO pipeline, image with WSClean or `tclean`, and give the FITS cube to the workflow: `-s data.cube=cube.fits`. After Hanning smoothing neighbouring channels share noise; set `processing.noise_correlation=2`.

## MeerKAT and ASKAP

Both have pipelines whose products (CARACal, oxkat; ASKAPsoft in CASDA) go straight into source finding, the cube workflow or `radio_multiwavelength`. Check two things first: whether the image is corrected for the primary beam, and whether the beam changes between channels. `spectral.cube.to_common_beam` fixes the second.
