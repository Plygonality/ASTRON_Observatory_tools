# Installation

Requirements: 64-bit Python 3.11–3.13; Windows, macOS or Linux. Step-by-step
help for beginners: [click-by-click guide, part B](click_by_click_guide.md#b-setting-up-the-environment).

```bash
git clone https://github.com/Plygonality/ACHIRD_Skywatch.git ACHIRD
cd ACHIRD
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1   CMD: .venv\Scripts\activate.bat
# macOS/Linux:        source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[all]" -e "./toolbox[all]"
achird doctor                               # expect "status": "OK", and "ready" for both sub tools
```

This installs ACHIRD with [Achird Radio](../toolbox/README.md) and
[Achird Transient Hunter](../src/achird/transient_hunter/README.md). Achird Radio is partly C++, so it needs a
compiler. You can also install less:

| You want | Command |
|---|---|
| Windows, without a compiler | `powershell -ExecutionPolicy Bypass -File install_windows.ps1`, after putting a [ready-made file](https://github.com/Plygonality/ACHIRD_Skywatch/releases) in `toolbox\dist` ([details](../toolbox/README.md#windows)) |
| No radio data | `python -m pip install -e ".[all]"` |
| Only images, light curves and spectra | `python -m pip install -e ".[archives]"` (add `,roman` for Roman ASDF files) |

Developers: `python -m pip install -e ".[dev,archives,transient-hunter]"`, then `python -m pytest -q` and `ruff check src tests`.

Conda users: create an environment with Python 3.12 and run the same `pip install -e` inside it.

Uninstall: delete the `.venv` folder, and `~/.achird/cache` if you want to clear catalogue caches. The folder
`~/.achird` also holds `candidates.db`, your list of candidates. Keep that file.
