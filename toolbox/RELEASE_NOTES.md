First release of Achird Radio (command `achird-radio`): tools and complete workflows for public radio-telescope data, with the focus on LOFAR and Apertif/WSRT, and with NASA and ESA archives for other wavelengths.

Achird (say *AY-churd*) is a double star in Cassiopeia. The toolbox was first called *ASTRON public data toolbox*, with the command `apdt`, which still works. It has no connection with ASTRON, the Netherlands Institute for Radio Astronomy.

- Clients for 25 archives, with checked downloads and LOFAR staging
- Calibration, imaging, source finding, spectral lines, polarisation, time domain, multi-wavelength matching and statistics
- Six restartable workflows from archive to report, each with a synthetic mode that checks its results against known values
- Eight notebooks, the last one on real LOFAR, Apertif and ALMA data

**These files replace the earlier uploads of 0.1.0, which had the old name.** If you installed one of those, remove it first with `pip uninstall astron-research astron-public-data-toolbox`. In your own scripts, change `import apdt` to `import achird_radio`, and `import astron` to `import achird`. A container that you built needs to be built again.

The first upload also had errors. There, the command `workflow run` could print "All checks passed" when a check had been skipped, and for polarisation data from a real telescope when there was no check at all. **Fluxes from spectral-line cubes could be wrong as well**, by 15 % for the galaxy NGC 3351, so measure those again. Other measured values did not change. The [changelog](https://github.com/Plygonality/ASTRON_Observatory_tools/blob/toolbox-v0.1.0/toolbox/CHANGELOG.md) has the details.

## Install on Windows

You need 64-bit Python 3.11, 3.12 or 3.13 (`winget install Python.Python.3.12`), but no compiler. Download two files from *Assets* below: `achird-0.2.0-py3-none-any.whl`, and the toolbox file for your Python version (`cp312` means Python 3.12). Open PowerShell in the download folder and run:

```powershell
py -3.12 -m venv achird-radio-env
achird-radio-env\Scripts\python.exe -m pip install .\achird-0.2.0-py3-none-any.whl ".\achird_radio-0.1.0-cp312-cp312-win_amd64.whl[all]"
achird-radio-env\Scripts\achird-radio.exe doctor
achird-radio-env\Scripts\achird-radio.exe workflow run lotss_catalogue -w first
```

Five of the six workflows run on Windows itself. LOFAR visibilities, PyBDSF and WSClean need the Linux container, which the [README](https://github.com/Plygonality/ASTRON_Observatory_tools/blob/toolbox-v0.1.0/toolbox/README.md) explains.

## Install on Linux or macOS

You need Python 3.11 or later and a C++ compiler.

```bash
git clone -b toolbox-v0.1.0 https://github.com/Plygonality/ASTRON_Observatory_tools.git
cd ASTRON_Observatory_tools
pip install -e . -e "./toolbox[all]"
achird-radio doctor
```

## Know before you use it

- The toolbox finds and measures **candidates**. It does not decide that something is a discovery.
- Only ASTRON VO, the Apertif tables, LOFAR Surveys, ALMA and MAST were tested with real queries. The other archive clients were tested against simulated responses.
- Calibration was tested on simulated visibilities only, and has no model of the LOFAR station beam.
- The burst search has not been run on a real fast radio burst. LOFAR staging and the DP3, CASA, GPU and MPI routes have not been run.
- The Linux container has not been tried with Docker Desktop on Windows.

[Validation](https://github.com/Plygonality/ASTRON_Observatory_tools/blob/toolbox-v0.1.0/toolbox/docs/validation.md) lists what was compared with what, and the measured differences. The toolbox was developed with AI assistance under the direction of its author.
