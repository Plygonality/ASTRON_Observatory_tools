# Performance

Measured on a virtual machine with 4 processors (x86-64) and 15 GB of memory. Measure your own machine with `achird-radio bench`. On this shared machine, repeated runs differed by up to 50 %.

## Speed

| Step | Rate, 4 threads | Rate, 1 thread | Example |
|---|---|---|---|
| Direct prediction | 127 million visibilities × sources per s | 46 | 10⁹ visibilities and 100 sources: 13 min |
| Gridding (w-correction, 2048² pixels, accuracy 10⁻⁵) | 1.2 million visibilities per s | | 10⁹ visibilities: 14 min per pass |
| Flagging | 8.1 million visibilities per s | 2.1 | 10⁹ visibilities: 2 min |
| RM synthesis | 21 700 million pixels × channels × depths per s | 7 800 | 4096² pixels, 480 channels, 1000 depths: 6 min |
| Dedispersion | 10 600 million samples × channels × DMs per s | 2 800 | 1 hour of Apertif data, 384 channels, 2000 DMs: 2 min |
| Built-in source finder | 0.55 million pixels per s | | 10 000² pixels: 3 min |

The examples count computation only. Reading from disk often takes longer.

Gridding is slow for small numbers of visibilities, because the Fourier transforms of the whole image dominate then. For large data use WSClean.

## Memory

Cubes and Measurement Sets are read in blocks. `max_bytes` sets the block size; without it a quarter of the free memory is used. Private memory, measured with `max_bytes` = 100 MB:

| Step | 0.25 GB cube | 1.0 GB cube |
|---|---|---|
| Moments | 0.15 GB | 0.15 GB |
| Continuum subtraction with `path` | 0.12 GB | 0.11 GB |
| RM synthesis, 101 depths | 0.18 GB | 0.29 GB |

These steps hold the whole product in memory. Measured peaks, as a multiple of the size of the 32-bit input:

| Step | Memory |
|---|---|
| `source_mask` | 6 × the cube |
| `contsub_auto` | 7 × the cube |
| Built-in source finder | 10 × the image, or 40 bytes per pixel |

For large cubes, cut out the galaxy and its velocity range first, or give `contsub` the line channels and a `path`. The built-in imager keeps about ten images of the output size, plus a point spread function of twice the width when cleaning. `benchmarks/memory.py` repeats the measurements.

## Parallel work

| Level | Method |
|---|---|
| Kernels | OpenMP; `OMP_NUM_THREADS` sets the number |
| Blocks of a cube, sources, injections | `core.parallel.pmap` with `backend` `threads`, `processes` or `mpi`; `spectral.cube.to_dask` gives a lazy Dask array |
| Steps of a workflow | Snakemake `-j`, or a cluster with `--snakemake --executor slurm` |
| GPU | `rmsynth.synthesize(..., backend="cupy")`; WSClean with IDG through `WSCleanConfig(idg_mode="gpu")`. Neither was run during development |

When several processes run at once, give each fewer threads. The workflows do this themselves.

## Numerical precision

| Quantity | Precision |
|---|---|
| Coordinates (u, v, w), phases, gains, fits | 64 bit |
| Stored visibilities, images and cubes | 32 bit, 7 digits: enough for a dynamic range of 10⁶ |
| Sums over many samples (weights, moments, spectra) | 64 bit |
| Built-in gridding | relative error 10⁻⁵ by default (`accuracy`); below 2 × 10⁻⁵ the calculation runs in 64 bit |
| Prediction with an image (`degrid`) | the exact adjoint of gridding, to the same accuracy |

Parallel sums can differ in the last digit between runs with other numbers of threads. Random numbers use fixed seeds that are part of the settings.

## Choose sizes

- **Averaging**: `calibration.averaging.max_averaging` gives the longest interval and widest channel for an acceptable loss at the edge of the field.
- **Pixels**: 3 to 5 per beam. More pixels cost time and add no information.
- **Trial DMs**: `singlepulse.dm_plan` spaces them so that the extra smearing stays below 25 %.
