# How to analyse LoTSS images and catalogues

LoTSS covers the northern sky at 120 to 168 MHz with a 6″ beam. Data release 3 (February 2026) has 13.7 million sources over 88 % of the northern sky, with a median noise of 92 µJy/beam ([Shimwell et al. 2026](https://arxiv.org/abs/2602.15949)).

## Get the data

```bash
apdt cutout "NGC 891" --size 20 -o ngc891.fits                # image, 6″
apdt cutout "NGC 891" --size 60 --low -o ngc891_low.fits      # 20″, better for extended emission
apdt catalog lotss_dr3 150.12,2.21 --radius 0.5 -o field.ecsv # catalogue, standard columns
```

For whole mosaics and value-added catalogues with optical identifications and redshifts, see the release pages on [lofar-surveys.org](https://lofar-surveys.org).

## Analyse a field

```bash
apdt workflow run lotss_catalogue -w runs/field -s mode=live -s 'field.target=[180.0,45.0]' -s field.radius_deg=3
```

The workflow matches LoTSS with a 1.4 GHz survey and computes spectral indices, source counts and the astrometric offset.

## What to know about these data

- **Flux scale**: good to about 10 %. Add it in quadrature: `catalog.with_systematics(t, flux_scale=0.1)`.
- **Multi-component sources**: a large radio galaxy can appear as several entries. The value-added catalogues have them joined.
- **Spectral indices need upper limits.** At 1.4 GHz only the brighter and flatter sources are detected. Leaving out the rest makes the median too flat: -0.64 instead of the true -0.73 in our simulation, against -0.75 with limits.
- **Faint end**: near 5σ the catalogue is incomplete and fluxes are too high on average. The workflow starts the counts at 8σ. For counts below that, measure the completeness with `source_finding.completeness`.
- **Extended emission**: PyBDSF fluxes of diffuse sources are too low. Measure those in the 20″ image within a region.
- **Polarisation**: use the Stokes Q and U cubes of the release and the workflow `faraday_tomography`.

## Other LOFAR surveys

`apdt.data_access.lofar_surveys.RELEASES` lists the deep fields (Boötes, Lockman Hole, ELAIS-N1), high-resolution images, LoLSS at 54 MHz and LoDeSS at 14 to 30 MHz, with links.
