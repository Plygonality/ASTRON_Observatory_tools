# Notebooks

Each notebook runs offline in about a minute on simulated data with known properties, so you can compare every result with the truth. Where a public data set fits, a cell shows the call that downloads it.

| Notebook | Subject |
|---|---|
| [01](01_find_and_download_data.ipynb) | Search archives, get catalogues and cutouts, stage and download LOFAR data |
| [02](02_image_to_catalogue.ipynb) | From a radio image to a catalogue with errors; completeness and false detections |
| [03](03_calibrate_and_image_visibilities.ipynb) | Calibrate a Measurement Set, separate clock from ionosphere, make an image |
| [04](04_hi_cube.ipynb) | HI cube: continuum subtraction, moments, position-velocity diagram, spectrum fit |
| [05](05_polarisation.ipynb) | RM synthesis, RM-CLEAN, leakage |
| [06](06_multiwavelength.ipynb) | Identify optical counterparts, forced photometry, spectral energy distributions |
| [07](07_transients_and_bursts.ipynb) | Light curves, variability, transients, dispersed pulses |

Run them with Jupyter, or all at once: `jupyter execute notebooks/*.ipynb`.
