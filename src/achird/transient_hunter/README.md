# Achird Transient Hunter (`achird hunter`)

The sub tool of [ACHIRD](../../../README.md) that searches by itself. It watches public Roman WFI source catalogues on MAST for sources that appeared, vanished or changed.
Every 30 minutes it downloads new per-detector catalogues, builds light curves across all overlapping exposures,
checks TNS, SIMBAD and Gaia DR3, ranks what is left, makes before/after cutouts, writes a TNS report draft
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

Tested end to end on synthetic catalogues only (`pytest tests/test_transient_hunter.py`). The MAST, TNS, SIMBAD and Gaia connections were written
from their documentation and client code and have not yet run against the live services. `hunter doctor` tests each one,
using AT 2026anlz as the known object.

Archive behaviour (row caps, retries, file names) follows the notes in RomanSpaceTelescope/roman-mast-tools.
MIT licence, see [LICENSE](LICENSE). Written with AI assistance.
