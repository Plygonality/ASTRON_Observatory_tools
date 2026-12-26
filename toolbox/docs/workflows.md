# Workflows

A workflow is a Snakemake file, a settings file and a set of Python functions, one per step. Python code can call the functions directly.

## Run

```bash
achird radio workflow show lofar_lta_continuum             # all settings, with explanations
achird radio workflow init lofar_lta_continuum -w runs/a   # writes runs/a/config.yaml for you to edit
achird radio workflow run  lofar_lta_continuum -w runs/a -j 8
```

`-s section.key=value` changes one setting, `-c file.yaml` reads a file. Unknown settings are errors, so a typing mistake cannot pass unnoticed.

From Python: `achird_radio.workflows.common.run("lotss_catalogue", "runs/a", settings={"mode": "live"})`.

## Restart

Run the same command again. Finished steps are skipped. When you change a setting, only the steps that use it and those after them run again. After an update of the toolbox itself, use a new work folder: Snakemake does not see changes in the package.

## Result

| File | Contents |
|---|---|
| `report.md` | Results, checks with their accepted ranges, figures, limits |
| `summary.json` | The same for programs, with `"status"`: `passed`, `failed` or `incomplete` |
| `*/*.run.json` | Record of each step: settings, checksums, commands, versions |
| `logs/` | Output of each step |

`achird radio workflow run` ends with status 0 when all checks ran and passed, 2 when a check failed, 3 when a check could not run, and 1 when a step stops with an error. The products are there in every case but the last.

A check that could not run is listed with the reason, and the result then counts as incomplete. The checks look for known problems. On real data they cannot show that a result is right, so compare it with a published value where there is one.

## Candidates

`transient_timedomain` searches for unusual sources and pulses. Its finds are put in ACHIRD's list of candidates when the run ends, also when a check failed; the failed check is then a flag of the candidate. Finds in simulated data go in `achird_candidates.db` in the work folder instead. The [README](../README.md#candidates) has the commands.

## Clusters

Options after `--snakemake` go to Snakemake:

```bash
achird radio workflow run lofar_lta_continuum -w runs/a --snakemake --executor slurm --default-resources slurm_account=ACCOUNT
```

This needs the Snakemake plugin for your scheduler. The work folder must be on a disk that all nodes share.

## The workflows

Times are for the synthetic mode on 4 processors.

| Workflow | Steps | Time |
|---|---|---|
| `lofar_lta_continuum` | acquire → preprocess → calibrate → image → find → validate → report | 1 min |
| `lotss_catalogue` | acquire → counts, spectra → report | 10 s |
| `spectral_line_cube` | acquire → contsub → moments → measure → report | 1 min |
| `faraday_tomography` | acquire → leakage → synthesis → catalogue → report | 15 s |
| `radio_multiwavelength` | acquire → identify → photometry, spectra → report | 10 s |
| `transient_timedomain` | acquire → image series, single pulses → report | 15 s |

## What each result depends on

Every measurement needs some conditions to hold. This table lists them, with the check that tests each one on your own data.

| Workflow | Condition | Tested by |
|---|---|---|
| `spectral_line_cube` | The noise model describes the whole field | Noise in the outer against the inner third, from negative values in line-free channels |
| | Noise and continuum are not taken for emission | Mean of the profile outside the line |
| | There are no artefacts around the emission | Noise outside the emission, in line channels against other channels |
| | Choosing the area from the same data does not change the flux | Copies of the emission in the cube's own noise, measured again in the same way; the flux is corrected for it |
| | The interferometer sees all emission | Sum outside the emission, which finds strong cases only. With a cube from a single dish in `flux.single_dish`: the ratio of both fluxes |
| | The emission is bright enough for the mask | Not tested; the report says so |
| | The gas moves on circles (position angle) | Not tested; compare with the velocity field |
| `faraday_tomography` | One noise value holds for the whole field | Noise at empty positions, against the prediction and from outer to inner field |
| | The detection limit is high enough | Detections at empty positions, scaled to the size of the catalogue |
| | The ionosphere is corrected in the cubes | Not tested; the report says so |
| `lotss_catalogue` | Few matches are by chance | Expected fraction of chance matches |
| | The two surveys share one coordinate frame and flux scale | Position offset; median spectral index against published values |
| `lofar_lta_continuum` | The flux scale and positions are right | Fluxes and positions against a published catalogue |
| | Averaging does not smear sources | Computed peak loss at the edge of the image |
| `radio_multiwavelength` | The identifications are reliable | The same search at random positions, and the reliability from the likelihood ratios |
| `transient_timedomain` | Flux errors are right, and most sources are constant | Median reduced chi-squared of the other sources |
| | Interference does not look like a pulse | The same search on time-reversed data |

## Synthetic mode

Each workflow simulates its input with realistic problems: gain errors, interference, a flux-scale error per epoch, offset coordinate frames, instrumental leakage. The checks compare the results with the true values. Run it once after installation, and again after you change code. It shows that the steps work together; it does not show that a real data set is well calibrated.
