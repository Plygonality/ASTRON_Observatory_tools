# Architecture

## A sub tool in a package of its own

| Package | Folder | Import name | Purpose |
|---|---|---|---|
| `achird` | repository root | `achird` | The main tool: calibrated images and light curves from many observatories, the list of candidates, and Achird Transient Hunter |
| `achird-radio` | `toolbox/` | `achird_radio` | Achird Radio: radio interferometry and public archives |

`achird radio` starts this package. It uses the download, TAP and provenance code of `achird`, and puts its finds in the same candidate database (`workflows/candidates.py`). It is a separate package because part of it is C++: `achird` stays pure Python and installs without a compiler. Both always have the same version number. ACHIRD's [architecture page](../../docs/architecture.md#10-sub-tools-and-the-shared-candidate-database) describes how sub tools and the database work.

## Layers

```
workflows, cli, notebooks           how steps are combined
        │
calibration  imaging  source_finding  spectral  polarimetry
time_domain  multiwavelength  statistics  visualisation
        │                                   │
data_access                          external programs
        │                            (WSClean, DP3, AOFlagger, CASA)
core: image, ms, contracts, provenance, parallel, cache, external
        │
cpp/kernels.cpp
```

Science modules do not contact archives and do not depend on workflows. They take arrays, tables, `RadioImage` objects or paths and return the same. You can therefore use any function on its own.

## What passes between steps

| Object | On disk | Rules |
|---|---|---|
| Visibilities | Measurement Set | `UVW` and phases follow the casacore convention; `WEIGHT_SPECTRUM` is 1/σ². See `core/ms.py` |
| Image or cube | FITS | `RadioImage` holds data, coordinates, beam, frequencies (Hz) and unit. Data without a beam are refused where a beam is needed |
| Source catalogue | ECSV or FITS | Fixed columns and units: positions in degrees (ICRS), errors in arcsec, fluxes in Jy, sizes in arcsec (FWHM), frequency in MHz. `core/contracts.py` checks them |
| Gain solutions | H5parm | Readable by DP3 and LoSoTo |
| Record of a step | `*.run.json` | Settings, checksums of inputs and outputs, commands, versions, measured numbers |

Conventions that differ between programs are fixed once:

- Spectral index: S ∝ ν^α, so most sources have a negative α.
- Beam and source position angles run from north through east.
- Velocities are in the radio convention unless you ask for the optical one, in the frame of the cube.
- Rotation measure: χ = χ₀ + RM λ².

## Errors

- Missing data stay missing (NaN, masked, or an upper limit). Nothing is replaced by a default value.
- Problems raise an exception that says what to do. All exceptions extend `AchirdError`.
- An archive that fails is reported as failed, never as "no results".
- Simulated data carry a mark in the FITS header, the Measurement Set, the table or the filterbank header. Figures and reports made from them say so.

## External programs

`core/external.py` runs programs directly, or in a container when `ACHIRD_RADIO_CONTAINER` is set (`docker:IMAGE` or `apptainer:FILE.sif`). It keeps the log and version of each run. Set `ACHIRD_RADIO_CONTAINER_MOUNTS` to a list of extra folders that the container must see, separated by colons, or by semicolons on Windows. `achird radio container COMMAND` runs a whole `achird-radio` command in the container. On Windows, `C:\data` appears there as `/c/data`.

## Why C++

The kernels cover steps where no suitable component could be reused and Python would be too slow: SumThreshold flagging, the gain solver, direct Fourier prediction, averaging with weights, Högbom CLEAN, RM-CLEAN and dedispersion. Gridding uses ducc0. The kernels run on several threads and are compiled without `-ffast-math`, because that option breaks the handling of blank values.

## Adding to the toolbox

- **An archive**: add an entry to `data_access/registry.py`. If it has TAP and ObsCore, `unified.search` then includes it. Add a test with a recorded response.
- **A workflow**: make a folder in `workflows/` with `config.yaml`, `Snakefile` and `steps.py`. Give it a synthetic mode with checks against the truth. `tests/test_workflows.py` runs it.
