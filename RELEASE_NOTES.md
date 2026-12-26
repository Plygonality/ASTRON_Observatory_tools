ACHIRD searches public telescope data for unusual sources, measures them and keeps a list of candidates for you to check. This version makes it one tool with two sub tools:

| Part | Command | What it's for |
|---|---|---|
| ACHIRD | `achird` | Images, light curves and spectra from Roman, JWST, Hubble, TESS and other observatories |
| Achird Radio | `achird radio` | Data from radio telescopes, such as LOFAR, Apertif and ALMA |
| Achird Transient Hunter | `achird hunter` | Watches Roman's public catalogues by itself, for sources that appear, vanish or change |

## New in 0.1.1

- **One command.** `achird --help` shows everything, sorted by purpose. The old commands `achird-radio` and `hunter` still work.
- **One list of candidates.** What Achird Radio and Achird Transient Hunter find now goes in the same list as the finds of ACHIRD itself. `achird candidates list` shows them all. Finds in simulated data stay out of it.
- **Fewer false finds.** Achird Transient Hunter now looks at its best candidates in the images of both dates. It drops the ones that didn't change, and streaks of light from bright stars.
- **Your own selection.** `achird candidates add` puts rows from any catalogue in the list, for example radio sources with a very steep spectrum.
- **One version number.** ACHIRD and its sub tools now always have the same number. Before, ACHIRD was 0.2.0 and Achird Radio 0.1.0. So 0.1.1 is newer than both.
- The project has a new address: `github.com/Plygonality/ACHIRD_Skywatch`. Links to the old address still work.

The list is the file `.achird/candidates.db` in your home folder. If the folder you work in has a file `achird_candidates.db` from an earlier version, that one is still used. The [changelog](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.1/CHANGELOG.md) has all changes.

## Install on Windows

You need 64-bit Python 3.11, 3.12 or 3.13 (`winget install Python.Python.3.12`), but no compiler. Download two files from *Assets* below: `achird-0.1.1-py3-none-any.whl`, and the `achird_radio` file for your Python version (`cp312` means Python 3.12). Open PowerShell in the download folder and run:

```powershell
py -3.12 -m venv achird-env
achird-env\Scripts\python.exe -m pip install ".\achird-0.1.1-py3-none-any.whl[all]" ".\achird_radio-0.1.1-cp312-cp312-win_amd64.whl[all]"
achird-env\Scripts\achird.exe doctor
achird-env\Scripts\achird.exe radio workflow run lotss_catalogue -w first
```

This installs ACHIRD with both sub tools. If you have an earlier version, run the second command in the environment that you already have.

Two things need a bit more. Achird Transient Hunter can run every 30 minutes and send alerts to your phone, which its [README](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.1/src/achird/transient_hunter/README.md) explains. LOFAR visibilities, PyBDSF and WSClean need a Linux container; see the [README of Achird Radio](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.1/toolbox/README.md).

## Install on Linux or macOS

You need Python 3.11 or later and a C++ compiler.

```bash
git clone -b v0.1.1 https://github.com/Plygonality/ACHIRD_Skywatch.git
cd ACHIRD_Skywatch
pip install -e ".[all]" -e "./toolbox[all]"
achird doctor
```

## Know before you use it

- ACHIRD finds and measures **candidates**. It doesn't decide that something is a discovery, and most candidates have an ordinary explanation.
- Two tools that find the same object give two candidates. ACHIRD doesn't merge them.
- Only the time-domain workflow of Achird Radio searches for candidates by itself. The other five measure and make catalogues.
- Of the archives, ASTRON VO, the Apertif tables, LOFAR Surveys, ALMA and MAST were tested with real queries. The others were tested with simulated answers.
- Achird Transient Hunter has now run on 1,296 of Roman's real catalogues, and [its README](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.1/src/achird/transient_hunter/README.md#status) has the result. It found the known transient AT 2026anlz, but false finds can still get through. The checks with TNS and SIMBAD have only been tested with simulated answers.
- The burst search has not been run on a real fast radio burst. Calibration was tested on simulated radio data only.

[Validation](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.1/toolbox/docs/validation.md) lists what was compared with what, and the measured differences. ACHIRD was developed with AI assistance under the direction of its author.
