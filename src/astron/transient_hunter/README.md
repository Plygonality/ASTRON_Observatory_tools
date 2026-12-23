# Transient Hunter

Optional component of [ASTRON](../../../README.md), in `astron.transient_hunter`. It has its own command (`hunter`),
settings and database, and does not write to the ASTRON candidate catalogue.

Watches public Roman WFI source catalogues on MAST and looks for sources that appeared, vanished or changed.
Every 30 minutes it downloads new per-detector catalogues, builds light curves across all overlapping exposures,
checks TNS, SIMBAD and Gaia DR3, ranks what is left, makes before/after cutouts, writes a TNS report draft
and alerts your phone.

## Start (Windows)

1. Get a checkout of the ASTRON repository, open PowerShell in its root folder, run
   `powershell -ExecutionPolicy Bypass -File src\astron\transient_hunter\setup.ps1`
2. In `transient-hunter-data\config.toml` (in your user folder) fill in `tns.user_id` and `tns.user_name`. Rerun setup.
3. Install the ntfy app and subscribe to the topic that setup prints.

Other systems: from the repository root, `pip install ".[transient-hunter-images]"`, then run `hunter run` from cron or a
systemd timer. The smaller `transient-hunter` extra leaves out the packages for before/after cutouts.

Coming from the standalone 0.1.0 package: the settings folder and database are unchanged. Rerun `setup.ps1`, or
`pip uninstall transient-hunter` before installing, because both packages provide the `hunter` command.

Commands: `hunter doctor`, `hunter run`, `hunter open`, `hunter test-push`.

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
