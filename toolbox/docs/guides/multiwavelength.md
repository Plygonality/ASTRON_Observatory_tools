# How to combine radio data with JWST, HST and other surveys

```bash
achird radio workflow run radio_multiwavelength -w runs/field -s mode=live -s 'field.target=[150.12,2.21]' -s field.radius_arcmin=6 \
  -s 'optical.mast_missions=[JWST]' -s optical.mast_filter=F444W
```

## What the steps do

1. **Acquire.** Radio catalogue from the ASTRON VO, NVSS and FIRST for more radio frequencies, Pan-STARRS from VizieR, and a drizzled image from MAST.
2. **Identify.** The offset between the radio and optical frames is measured and removed. Then each candidate gets a likelihood ratio from its distance, the position errors and its magnitude.
3. **Photometry.** Flux in the image at each counterpart, or at the radio position when there is none.
4. **Spectra.** Radio spectra from all surveys. Luminosities where a redshift is known.

## Better results

- **Use a deep near-infrared catalogue.** Radio galaxies are red, and Pan-STARRS misses the distant ones. Give your own catalogue with `optical.catalog`; it needs `ra`, `dec` in degrees and a magnitude (`optical.mag_column`).
- **Small fields give poor statistics.** The magnitude distribution of true counterparts is measured from the data. With fewer than about 100 radio sources, treat the reliabilities as rough.
- **Apertures.** Set `optical.aperture_correction` for the filter: the JWST and HST handbooks list the enclosed energy.
- **JWST images** are in MJy/sr; the workflow converts them. NIRCam and MIRI frames can be off by a few tenths of an arcsecond, so look at the offset in the report.

## X-ray, infrared and spectroscopy

```python
from achird_radio.data_access import catalogs, space
space.heasarc_search("chanmaster", (150.12, 2.21), 0.1)     # Chandra observations
catalogs.irsa("allwise_p3as_psd", (150.12, 2.21), 0.05)      # WISE
space.gaia_search((150.12, 2.21), 0.1)                       # stars, to check the astrometry
```

`multiwavelength.sed` fits radio spectra with absorption or a thermal part, and dust with a modified blackbody. It handles upper limits. `q_ir` gives the far-infrared to radio ratio, which separates star formation from active nuclei.
