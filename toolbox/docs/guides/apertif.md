# How to analyse Apertif and WSRT data

Apertif observed with 40 beams at once at 1.4 GHz with the Westerbork telescope, from 2019 to 2022.

## Imaging data (DR1)

```python
from apdt.data_access import apertif
t = apertif.products("continuum", target=(35.0, 42.3), radius_deg=0.5)
```

The first argument is `continuum`, `polarisation`, `hi_cubes`, `hi_beam_cubes` or `flux_calibrators`. The [release paper](https://arxiv.org/abs/2208.05348) describes the data.

What to know:

- **The continuum images are not corrected for the primary beam.** Divide by the beam model of the compound beam before you use fluxes: `imaging.primary_beam.correct_with_beam_image`. The beams are not symmetric, so the release's beam images are better than a formula.
- The visibilities are on tape. The ASTRON help desk stages them.
- Neighbouring beams overlap. `imaging.mosaic.mosaic` combines them with the right weights.

### HI

```bash
apdt workflow run spectral_line_cube -w runs/hi -s mode=live -s 'data.apertif_target=[35.0,42.3]' -s data.apertif_match=cube2 -s line.distance_mpc=20
```

A beam has several cubes in different frequency ranges. `data.apertif_match` selects one by a part of its address; leave it out and the workflow stops with a list of the addresses. Take the cube that covers your velocity. Treat the cubes as not corrected for the primary beam, like the images.

## Time-domain data (DR1 and DR2)

The beam-formed data are PSRFITS files with 384 channels of 0.8 MHz, 2.048 ms sampling and 1 bit per sample ([release paper](https://arxiv.org/abs/2205.12362)).

```bash
apdt workflow run transient_timedomain -w runs/frb -s mode=live -s 'data.beamformed=[file1.fits,file2.fits]' -s pulses.dm_max=2000 -s pulses.chunk_s=120
```

- Files are read in pieces with an overlap, so their size does not matter.
- At 1 bit the noise statistics are fine for weak pulses, but very strong ones are clipped.
- The search keeps 82 to 89 % of the ideal signal-to-noise ratio, because trial DMs and widths are discrete.
- Look at the same time in neighbouring beams. A burst appears in one beam or a few adjacent ones, interference in many.
- For complete surveys use AMBER, the GPU search that Apertif ran in real time.

## Older WSRT data

The ASTRON VO has the SAURON HI survey (`sauron`) and WENSS is in VizieR (`catalogs.survey("wenss", ...)`). List all tables with `apdt.data_access.astron_vo.find_tables("%")`.
