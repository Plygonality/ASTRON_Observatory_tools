# Workflows

A workflow is a Snakemake file, a settings file and a set of Python functions, one per step. Python code can call the functions directly.

## Run

```bash
apdt workflow show lofar_lta_continuum             # all settings, with explanations
apdt workflow init lofar_lta_continuum -w runs/a   # writes runs/a/config.yaml for you to edit
apdt workflow run  lofar_lta_continuum -w runs/a -j 8
```

`-s section.key=value` changes one setting, `-c file.yaml` reads a file. Unknown settings are errors, so a typing mistake cannot pass unnoticed.

From Python: `apdt.workflows.common.run("lotss_catalogue", "runs/a", settings={"mode": "live"})`.

## Restart

Run the same command again. Finished steps are skipped. When you change a setting, only the steps that use it and those after them run again. After an update of the toolbox itself, use a new work folder: Snakemake does not see changes in the package.

## Result

| File | Contents |
|---|---|
| `report.md` | Results, checks with their accepted ranges, figures, limits |
| `summary.json` | The same for programs, with `"passed": true` or `false` |
| `*/*.run.json` | Record of each step: settings, checksums, commands, versions |
| `logs/` | Output of each step |

`apdt workflow run` ends with status 0 when all checks pass, 2 when a check fails and 1 when a step stops with an error. A failed check is a reason to look; the products are still there.

## Clusters

Options after `--snakemake` go to Snakemake:

```bash
apdt workflow run lofar_lta_continuum -w runs/a --snakemake --executor slurm --default-resources slurm_account=ACCOUNT
```

This needs the Snakemake plugin for your scheduler. The work folder must be on a disk that all nodes share.

## The workflows

Times are for the synthetic mode on 4 processors.

| Workflow | Steps | Time |
|---|---|---|
| `lofar_lta_continuum` | acquire → preprocess → calibrate → image → find → validate → report | 1 min |
| `lotss_catalogue` | acquire → counts, spectra → report | 10 s |
| `spectral_line_cube` | acquire → contsub → moments → measure → report | 25 s |
| `faraday_tomography` | acquire → leakage → synthesis → catalogue → report | 15 s |
| `radio_multiwavelength` | acquire → identify → photometry, spectra → report | 10 s |
| `transient_timedomain` | acquire → image series, single pulses → report | 15 s |

## Synthetic mode

Each workflow simulates its input with realistic problems: gain errors, interference, a flux-scale error per epoch, offset coordinate frames, instrumental leakage. The checks compare the results with the true values. Run it once after installation, and again after you change code. It shows that the steps work together; it does not show that a real data set is well calibrated.
