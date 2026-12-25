# Notebooks

Notebooks 1 to 7 run offline in about a minute each, on simulated data with known properties, so you can compare every result with the truth. Notebook 8 downloads real public data (30 MB, no account) and compares the results with published ones.

| Notebook | Subject |
|---|---|
| [01](01_find_and_download_data.ipynb) | Search archives, get catalogues and cutouts, stage and download LOFAR data |
| [02](02_image_to_catalogue.ipynb) | From a radio image to a catalogue with errors; completeness and false detections |
| [03](03_calibrate_and_image_visibilities.ipynb) | Calibrate a Measurement Set, separate clock from ionosphere, make an image |
| [04](04_hi_cube.ipynb) | HI cube: continuum subtraction, moments, position-velocity diagram, spectrum fit |
| [05](05_polarisation.ipynb) | RM synthesis, RM-CLEAN, leakage |
| [06](06_multiwavelength.ipynb) | Identify optical counterparts, forced photometry, spectral energy distributions |
| [07](07_transients_and_bursts.ipynb) | Light curves, variability, transients, dispersed pulses |
| [08](08_real_data.ipynb) | **Real data**: a LOFAR image against the published catalogue, a search for new sources, LOFAR with Apertif, an ALMA cube of NGC 3351 |

Run them with Jupyter, or all at once: `jupyter execute notebooks/0[1-7]*.ipynb`.
