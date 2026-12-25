First release of the Radio Sky Toolbox (command `apdt`): tools and complete workflows for public radio-telescope data, with the focus on LOFAR and Apertif/WSRT, and with NASA and ESA archives for other wavelengths.

It was first called *ASTRON public data toolbox*. The package `astron-public-data-toolbox`, its files and the command `apdt` keep their names in 0.1.0.

- Clients for 25 archives, with checked downloads and LOFAR staging
- Calibration, imaging, source finding, spectral lines, polarisation, time domain, multi-wavelength matching and statistics
- Six restartable workflows from archive to report, each with a synthetic mode that checks its results against known values
- Eight notebooks, the last one on real LOFAR, Apertif and ALMA data

**These files replace the first upload of 0.1.0 from earlier on 25 December 2026.** In that upload, `apdt workflow run` could print "All checks passed" when a check had been skipped, and for polarisation data from a real telescope when there was no check at all. If you installed it before, download the files again and add `--force-reinstall --no-deps` to the `pip install` command. **Fluxes from spectral-line cubes could be wrong as well**, by 15 % for the galaxy NGC 3351, so measure those again. Other measured values did not change. The [changelog](https://github.com/Plygonality/ASTRON_Observatory_tools/blob/toolbox-v0.1.0/toolbox/CHANGELOG.md) has the details.

## Install on Windows

You need 64-bit Python 3.11, 3.12 or 3.13 (`winget install Python.Python.3.12`), but no compiler. Download two files from *Assets* below: `astron_research-0.2.0-py3-none-any.whl`, and the toolbox file for your Python version (`cp312` means Python 3.12). Open PowerShell in the download folder and run:

```powershell
py -3.12 -m venv apdt-env
apdt-env\Scripts\python.exe -m pip install .\astron_research-0.2.0-py3-none-any.whl ".\astron_public_data_toolbox-0.1.0-cp312-cp312-win_amd64.whl[all]"
apdt-env\Scripts\apdt.exe doctor
apdt-env\Scripts\apdt.exe workflow run lotss_catalogue -w first
```

Five of the six workflows run on Windows itself. LOFAR visibilities, PyBDSF and WSClean need the Linux container, which the [README](https://github.com/Plygonality/ASTRON_Observatory_tools/blob/toolbox-v0.1.0/toolbox/README.md) explains.

## Install on Linux or macOS

You need Python 3.11 or later and a C++ compiler.

```bash
git clone -b toolbox-v0.1.0 https://github.com/Plygonality/ASTRON_Observatory_tools.git
cd ASTRON_Observatory_tools
pip install -e . -e "./toolbox[all]"
apdt doctor
```

## Know before you use it

- The toolbox finds and measures **candidates**. It does not decide that something is a discovery.
- Only ASTRON VO, the Apertif tables, LOFAR Surveys, ALMA and MAST were tested with real queries. The other archive clients were tested against simulated responses.
- Calibration was tested on simulated visibilities only, and has no model of the LOFAR station beam.
- The burst search has not been run on a real fast radio burst. LOFAR staging and the DP3, CASA, GPU and MPI routes have not been run.
- The Linux container has not been tried with Docker Desktop on Windows.

[Validation](https://github.com/Plygonality/ASTRON_Observatory_tools/blob/toolbox-v0.1.0/toolbox/docs/validation.md) lists what was compared with what, and the measured differences. The toolbox was developed with AI assistance under the direction of its author.
