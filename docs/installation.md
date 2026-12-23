# Installation

Requirements: 64-bit Python 3.11–3.13; Windows, macOS or Linux. Step-by-step
help for beginners: [click-by-click guide, part B](click_by_click_guide.md#b-setting-up-the-environment).

```bash
git clone https://github.com/Plygonality/ASTRON---Astronomical-Survey-and-Transient-Research-Observatory-Network.git ASTRON
cd ASTRON
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1   CMD: .venv\Scripts\activate.bat
# macOS/Linux:        source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[archives]"      # add ,roman for Roman ASDF; ,align for reproject; or .[all]
astron doctor                               # expect "status": "OK"
```

Optional [Transient Hunter](../src/astron/transient_hunter/README.md): `python -m pip install -e ".[transient-hunter]"`, or `.[transient-hunter-images]` for cutouts.

Developers: `python -m pip install -e ".[dev,archives,transient-hunter]"`, then `python -m pytest -q` and `ruff check src tests`.

Conda users: create an environment with Python 3.12 and run the same `pip install -e` inside it.

Uninstall: delete the `.venv` folder (and `~/.astron/cache` if you want to clear catalogue caches).
