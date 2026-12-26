# How to analyse LoTSS images and catalogues

LoTSS covers the northern sky at 120 to 168 MHz with a 6″ beam. Data release 3 (February 2026) has 13.7 million sources over 88 % of the northern sky, with a median noise of 92 µJy/beam ([Shimwell et al. 2026](https://arxiv.org/abs/2602.15949)).

## Get the data

```bash
achird radio cutout "NGC 891" --size 20 -o ngc891.fits                # image, 6″
achird radio cutout "NGC 891" --size 60 --low -o ngc891_low.fits      # 20″, better for extended emission
achird radio catalog lotss_dr3 150.12,2.21 --radius 0.5 -o field.ecsv # catalogue, standard columns
```

For whole mosaics and value-added catalogues with optical identifications and redshifts, see the release pages on [lofar-surveys.org](https://lofar-surveys.org).

## Analyse a field

```bash
achird radio workflow run lotss_catalogue -w runs/field -s mode=live -s 'field.target=[180.0,45.0]' -s field.radius_deg=3
```

The workflow matches LoTSS with a 1.4 GHz survey and computes spectral indices, source counts, the fraction of resolved sources and the astrometric offset. `field.comparison` selects the second survey:

| Second survey | Setting | Depth |
|---|---|---|
| NVSS, FIRST and other all-sky surveys, from VizieR | `nvss` (default), `first`, `racs_low`, … | 1 to 2.5 mJy |
| Apertif deep mosaics, from the ASTRON VO | `apertif_bootes`, `apertif_elais`, `apertif_lockman` | about 0.4 mJy |

Set `field.comparison_limit_mjy` to the depth of the survey that you choose, because it sets the upper limits.

## What to know about these data

- **Flux scale**: good to about 10 %. Add it in quadrature: `catalog.with_systematics(t, flux_scale=0.1)`.
- **Multi-component sources**: a large radio galaxy can appear as several entries. The value-added catalogues have them joined.
- **Spectral indices need upper limits.** At 1.4 GHz only the brighter and flatter sources are detected. Leaving out the rest makes the median too flat: -0.64 instead of the true -0.73 in our simulation, against -0.75 with limits.
- **Resolved sources**: do not compare the fitted size with the 6″ beam. Averaging, mosaicking and the ionosphere blur every source: in a real DR3 field, point sources have a total flux of 1.25 times the peak flux. `catalog.resolved_sources` finds this factor from the data. With the ideal beam 90 % of the sources would count as resolved, with the measured one 15 %.
- **Faint end**: near 5σ the catalogue is incomplete and fluxes are too high on average. The workflow starts the counts at 8σ. For counts below that, measure the completeness with `source_finding.completeness`.
- **Extended emission**: PyBDSF fluxes of diffuse sources are too low. Measure those in the 20″ image within a region.
- **Polarisation**: use the Stokes Q and U cubes of the release and the workflow `faraday_tomography`.

## Other LOFAR surveys

`achird_radio.data_access.lofar_surveys.RELEASES` lists the deep fields (Boötes, Lockman Hole, ELAIS-N1), high-resolution images, LoLSS at 54 MHz and LoDeSS at 14 to 30 MHz, with links.
