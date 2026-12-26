# Achird Transient Hunter (`achird hunter`)

The sub tool of [ACHIRD](../../../README.md) that searches by itself. It watches public Roman WFI source catalogues on MAST for sources that appeared, vanished or changed.
Every 30 minutes it downloads new per-detector catalogues, builds light curves across all overlapping exposures,
checks TNS, SIMBAD and Gaia DR3, looks at the best ones in the images of both dates, writes a TNS report draft
and alerts your phone.

What it reports goes in the list of candidates that all ACHIRD tools share: `achird candidates list` shows it next to
the finds from other telescopes. When a candidate turns out to be a known object, that is added to its record.

## Start (Windows)

1. Get a checkout of the ACHIRD repository, open PowerShell in its root folder, run
   `powershell -ExecutionPolicy Bypass -File src\achird\transient_hunter\setup.ps1`
2. In `transient-hunter-data\config.toml` (in your user folder) fill in `tns.user_id` and `tns.user_name`. Rerun setup.
3. Install the ntfy app and subscribe to the topic that setup prints.

Other systems: from the repository root, `pip install ".[transient-hunter-images]"`, then run `achird hunter run` from cron or a
systemd timer. The extra `all` includes it too. The smaller `transient-hunter` extra leaves out the packages for before/after cutouts.

Coming from the standalone 0.1.0 package: the settings folder and database are unchanged. Rerun `setup.ps1`, or
`pip uninstall transient-hunter` before installing, because both packages provide the `hunter` command.

Commands: `achird hunter doctor`, `achird hunter run`, `achird hunter open`, `achird hunter test-push`. The first command,
`hunter`, still works.

## How it keeps false finds out

Most sources that seem to appear or vanish in Roman's catalogues did not. Two things cause nearly all of them:

* **The catalogue misses a source that is there**, for example where the diffraction spike of a bright star crosses it. So a
  source only counts as gone if the catalogues do list it in every exposure of the dates on which it is bright.
* **The catalogue lists a piece of a diffraction spike.** Spikes lie elsewhere on every date. Something new that is wider
  than 1.2 arcsec is left out, because a point source is not that wide.

What is left and reaches `alert.min_score` is looked at in the images, `alert.cutouts_per_cycle` candidates per cycle:

* It measures the source in one image of each date. If it is there on both dates without a change of at least
  `detect.min_delta_mag`, it gets the status `artefact`. So does a line, such as a spike.
* If it is there on both dates but changed, the measured change replaces the limit from the catalogue.
* Artefacts stay on the dashboard, below the rest. They cause no alert and do not go in the shared list.
* A candidate that has to wait for its turn is reported after its images were looked at. If the images cannot be read
  in three cycles, it is reported with `Images: not checked`. This is also the case with `cutouts_per_cycle = 0`, or
  without the packages of the extra `transient-hunter-images`.

## Its candidates in the shared list

* A candidate is added when it is new and its score reaches `alert.min_score`, the same rule as for an alert.
* It starts as `DETECTED` with data kind `UNVERIFIED`, because no checksums of the catalogues are kept.
* The results of TNS, SIMBAD and Gaia are stored as evidence. They count as a cross-match only when all three were checked.
* The list is `.achird/candidates.db` in your home folder, or the file in the setting `ACHIRD_DB`. To use another one for
  this tool only, fill in `db` under `[candidates]` in `config.toml`. Settings files without that part keep working.
* More than 200 new candidates in one cycle point to bad data. They stay on the dashboard, because nothing can be deleted
  from the list. A higher `alert.min_score` lets the best of them through.
* If the list cannot be written, the search goes on, `hunter.log` says so, and the next cycle tries again.

## What it does not do

* **It never submits to TNS.** A report is public and carries your name. You look at the cutouts, open the live TNS link, submit.
* It finds nothing in a field with one epoch. Two epochs in the same filter are the minimum.
* It works from catalogues, not difference images. Transients blended into a bright galaxy core are missed.
* The TNS copy is refreshed from a daily file, so the live link matters.
* Depth limits are estimates (5 times the typical faint-source error), not measured completeness.
* Fields where over 2% of sources change are treated as bad data and skipped. See `hunter.log`.

## Status

Tested end to end on synthetic catalogues and images (`pytest tests/test_transient_hunter.py`), and on 26 December 2026 on
1,296 of Roman's public catalogues of the COSMOS field (programmes 1049 and 1095, 24 October to 8 December 2026):

| Step | Candidates |
|---|---|
| Changed between dates according to the catalogues | 440 |
| Reached `alert.min_score` | 58 |
| Known star, according to Gaia | 2 |
| Looked at in the images | 56 |
| Dropped: did not change | 36 |
| Dropped: diffraction spike | 10 |
| Below `alert.min_score` with the change measured in the images | 2 |
| Reported | 8 |

AT 2026anlz, the known transient in this field, is one of the 8: it faded by 1.6 mag in F062. The others are not confirmed.
One is a faint diffraction spike that the check missed and one was too faint to measure, so look at the images yourself.

The search on MAST, the catalogues, the images and Gaia have been used live, Gaia through VizieR's mirror at Harvard. The
connections to TNS and SIMBAD have only been tested with simulated answers. `achird hunter doctor` tests each service, with
AT 2026anlz as the known object.

Archive behaviour (row caps, retries, file names) follows the notes in RomanSpaceTelescope/roman-mast-tools.
MIT licence, see [LICENSE](LICENSE). Written with AI assistance.
