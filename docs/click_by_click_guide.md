# ACHIRD click-by-click guide

This guide assumes no prior experience with Python, Git or the command line.
**Windows is described first**, with macOS/Linux differences in "macOS/Linux"
notes. Each step says **what to do**, **where**, **what it does**, **what you
should see**, **how to recognise an error** and **how to fix it**.

There are three different text windows ("terminals") on Windows. Commands
look similar in all of them but differ in a few places, which this guide
marks:

| Name | How to open | Prompt looks like |
|---|---|---|
| **PowerShell** | Start menu → type `PowerShell` → click *Windows PowerShell* | `PS C:\Users\you>` |
| **Command Prompt (CMD)** | Start menu → type `cmd` → click *Command Prompt* | `C:\Users\you>` |
| **VS Code terminal** | In VS Code: menu *Terminal* → *New Terminal* | usually PowerShell (`PS ...>`); the drop-down arrow next to `+` lets you choose *Command Prompt* |

To **type a command**: click inside the terminal, type (or paste with
right-click / `Ctrl+V`) the text in the grey box, press **Enter**. Do not type
the prompt itself (`PS C:\...>`).

Outputs shown below were produced by running the commands on the ACHIRD
synthetic demo data; your times, paths and IDs will differ.

---

## A. Getting the software

### A1. Open the repository page
1. **Do:** open a web browser and go to
   `https://github.com/Plygonality/ACHIRD_Skywatch`.
2. **You should see:** a list of folders (`src`, `docs`, `tests`, …) and below it this README.
3. **Error:** "404 — page not found" means the address is mistyped or the repository is not public yet. Check the address; if it is right, ask the owner for access.

### A2. Choose: ZIP download or Git clone
| | ZIP | Git clone |
|---|---|---|
| Needs Git installed | no | yes |
| Easy updates later | no (download again) | yes (`git pull`) |
| Recommended for | a quick look | regular use |

**ZIP:** click the green **Code** button → **Download ZIP**. The file goes to
your *Downloads* folder. Right-click it → **Extract All…** → choose
`C:\Users\<you>\Documents\` → **Extract**. You now have a folder whose name
ends in `-main` (or the branch name). Rename it to `ACHIRD` to keep commands short.
*Error:* Windows "path too long": extract to a short location such as `C:\ACHIRD`.

**Clone (recommended):** install Git first (B2), then in PowerShell:
```powershell
cd $HOME\Documents
git clone https://github.com/Plygonality/ACHIRD_Skywatch.git ACHIRD
```
*What it does:* copies the whole repository into `Documents\ACHIRD`.
*You should see:* `Cloning into 'ACHIRD'...` then `Resolving deltas: 100% ... done.`
*Error:* `'git' is not recognized` → Git is not installed or the terminal was
opened before installing it: close and reopen the terminal.
(CMD: `cd %USERPROFILE%\Documents` instead of `cd $HOME\Documents`.
macOS/Linux: `cd ~/Documents`.)

### A3. Where files are stored
| Thing | Location |
|---|---|
| ACHIRD source code | `Documents\ACHIRD\src\achird\` (do not edit unless developing) |
| Documentation | `Documents\ACHIRD\docs\` |
| Your virtual environment (B5) | `Documents\ACHIRD\.venv\` |
| Downloaded observations (suggested) | `Documents\ACHIRD\data\raw\` — kept read-only |
| Analysis results (suggested) | `Documents\ACHIRD\runs\` |
| Your list of candidates, shared by all ACHIRD tools | `C:\Users\<you>\.achird\candidates.db` (change with `ACHIRD_DB`) |
| Catalogue query cache | `C:\Users\<you>\.achird\cache\` (change with `ACHIRD_CACHE_DIR`) |

`data/` and `runs/` are listed in `.gitignore`, so your data is never uploaded by Git.

---

## B. Setting up the environment

### B1. Install Python
1. **Do:** go to `https://www.python.org/downloads/windows/`, download **Python 3.12** (64-bit "Windows installer").
2. Run the installer. **Tick "Add python.exe to PATH"** at the bottom of the first screen, then click **Install Now**.
3. **Check** in a *new* PowerShell window:
   ```powershell
   python --version
   ```
   **You should see:** `Python 3.12.x` (3.11 and 3.13 also work).
4. **Errors:**
   * The Microsoft Store opens, or `Python was not found` → PATH was not ticked. Re-run the installer → *Modify* → tick *Add Python to environment variables*. Or use `py -3.12` instead of `python` everywhere in this guide.
   * `Python 3.10` or older → install 3.12; then use `py -3.12` to choose it.

macOS: install from python.org or `brew install python@3.12`; use `python3`.
Linux: `sudo apt install python3.12 python3.12-venv` (Ubuntu); use `python3.12`.

### B2. Install Git (only for cloning)
Download from `https://git-scm.com/download/win`, run the installer with the default options. Check: `git --version` → `git version 2.x`.

### B3. Install VS Code (optional, recommended)
Download from `https://code.visualstudio.com/`, install with defaults. Then:
**File → Open Folder…** → choose `Documents\ACHIRD` → **Select Folder**. If
asked "Do you trust the authors?", click **Yes** (it is your own copy).
Install the **Python** extension when VS Code suggests it.

### B4. Open the integrated terminal
In VS Code: **Terminal → New Terminal**. A panel opens at the bottom, already
inside the `ACHIRD` folder. Outside VS Code, open PowerShell and run
`cd $HOME\Documents\ACHIRD`.
**Check:** `dir` (or `ls`) lists `README.md`, `pyproject.toml`, `src`.
*Error:* `Cannot find path` → the folder has a different name; check in File Explorer.

### B5. Create a virtual environment
```powershell
python -m venv .venv
```
*What it does:* makes a private Python inside `.venv` so ACHIRD's packages do not interfere with anything else.
*You should see:* no output, and a new `.venv` folder.
*Error:* `No module named venv` (Linux) → `sudo apt install python3.12-venv`.

### B6. Activate it (differs per terminal!)
| Terminal | Command |
|---|---|
| PowerShell / VS Code (PowerShell) | `.venv\Scripts\Activate.ps1` |
| Command Prompt / VS Code (CMD) | `.venv\Scripts\activate.bat` |
| macOS / Linux | `source .venv/bin/activate` |

**You should see:** `(.venv)` at the start of the prompt. You must activate
again every time you open a new terminal.
**Error (PowerShell only):** `running scripts is disabled on this system` → run once:
```powershell
Set-ExecutionPolicy -Scope CurrentUser RemoteSigned
```
answer `Y`, then activate again. (This only lets you run scripts you created
yourself and signed scripts from the internet.) Alternatively use Command Prompt.
VS Code may also ask "Select interpreter" — choose the one in `.venv`.

### B7. Install ACHIRD
```powershell
python -m pip install --upgrade pip
python -m pip install -e ".[archives]"
```
*What it does:* installs ACHIRD and its scientific libraries (a few minutes, ~500 MB).
`-e` means changes to the source take effect without reinstalling;
`[archives]` adds the archive-search and catalogue tools.
Add `,roman` (`".[archives,roman]"`) if you will read Roman ASDF files, or use
`".[all]"` for everything, including `achird hunter`. For radio data
(`achird radio`), run `powershell -ExecutionPolicy Bypass -File install_windows.ps1`
instead; [its README](../toolbox/README.md#windows) explains what that needs.
*You should see:* a long list ending in `Successfully installed ... achird-0.1.1 ...`.
*Errors:*
* `ERROR: Package 'achird' requires a different Python` → Python older than 3.11 inside the venv: delete `.venv`, recreate it with `py -3.12 -m venv .venv`.
* `Microsoft Visual C++ 14.0 is required` → a package has no prebuilt wheel for your Python; use Python 3.12 (wheels exist for all dependencies).
* Network/proxy errors → check your connection; behind a company proxy set `HTTPS_PROXY`.

### B8. Verify the installation
```powershell
achird doctor
```
**You should see** a JSON report ending in:
```
  "status": "OK",
  "problems": [],
```
`optional_packages` with `"version": null` just means that extra is not installed.
*Error:* `'achird' is not recognized` → the venv is not active (B6). As a fallback, `python -m achird.cli doctor` always works.

Optionally run the test suite (2–3 minutes): `python -m pip install -e ".[dev]"` then `python -m pytest -q`. Expected: `... passed` with no failures.

---

## C. Obtaining astronomical data

You can learn everything with the built-in **synthetic** data first:
```powershell
achird generate-demo data\demo
```
You should see a list of six files and `These files are SYNTHETIC. They are for learning and testing, not science.`
(macOS/Linux: `data/demo` — use `/` instead of `\` in all paths.)

### C1. Via the MAST portal (JWST, Hubble, TESS, Roman)
1. Go to `https://mast.stsci.edu/` → **MAST Portal** (or *Search Website*).
2. **Search target:** type a name (e.g. `M51`) or coordinates (`202.47 47.195`) in the search box; choose *Mission: JWST* (or HST/TESS); click the magnifying glass.
3. **Select observation:** results appear as rows. Useful columns: *Instrument*, *Filters*, *Exposure Time*, *Release Date* (data still in its proprietary period cannot be downloaded unless you are the PI or a co-investigator). Tick one row.
4. **Identify the product:** click the "Show products" icon (a stack of discs). In *Product Subgroup* choose a **calibrated** product:
   * JWST images: `CAL` (single exposure) or `I2D` (combined mosaic)
   * Hubble: `FLT`/`FLC` (single) or `DRZ`/`DRC` (combined)
   * TESS: `LC` (light curve) or `TP` (pixel file)
   * Not `UNCAL`, `RATE` or `RAW`: ACHIRD refuses uncalibrated products, with a message telling you which product to get.
5. **Download:** tick the product → click **Download** (basket) → *Download as zip* or cURL script. (For curl scripts: read them before running.)
6. **Place it:** extract into `Documents\ACHIRD\data\raw\<mission>\`.
7. **Verify:** `achird validate data\raw\jwst\jw..._cal.fits` → `"status": "VALID"` or `"VALID_WITH_WARNINGS"` (read the warnings). Files downloaded by hand are labelled `UNVERIFIED` (ACHIRD cannot prove where they came from). That is expected; it limits how far candidates can be classified. Use C3 to get `OBSERVATION`-labelled files.

ESO: `https://archive.eso.org/scienceportal/` → search → tick → *Download* → choose "Phase 3" science products.
ALMA: `https://almascience.org/aq/` → search → *Download* the `.pbcor.fits` image products (not the measurement sets).
Euclid: the ESA Euclid archive (`https://eas.esac.esa.int/`) → MER mosaics with their RMS and FLAG files.

### C2. Integrity and safety
* Never run `.exe`, `.bat`, `.sh` or other programs that come with data. ACHIRD refuses to download them.
* MAST lists file sizes and checksums; `achird verify FILE` prints the SHA-256 checksum and size and checks the sidecar.

### C3. Via the ACHIRD command line (records provenance)
```powershell
achird search --ra 202.47 --dec 47.195 --radius 3 --missions JWST --out found.csv
```
*What it does:* asks MAST for observations within 3 arcmin. *You should see:* a table and `found.csv`.
Pick an `obsid` from the table, then:
```powershell
achird products 87602960 --out products.csv
achird download --products products.csv --dest data\raw\jwst
achird verify data\raw\jwst\*.fits
```
*What it does:* downloads over HTTPS from the archive only, checks size and
checksum, checks that the content really is FITS/ASDF (not an error page),
makes the file read-only, writes `<file>.achird.json` (where and when it came from)
and a line in `data\raw\jwst\manifest.jsonl`. More than 10 files (change with `--max-files`) needs `--yes`.
*Errors:*
* `ERROR (ConnectionError …) If this is a network problem…` (exit code 3) → no internet / proxy / archive down.
* `Access denied (403) … does not bypass access controls` → proprietary data. If you are entitled, create a token at `https://auth.mast.stsci.edu/token` and set it **in the terminal only** (never in a file you commit):
  * PowerShell: `$env:MAST_API_TOKEN = "paste-token-here"`
  * CMD: `set MAST_API_TOKEN=paste-token-here`
  * macOS/Linux: `export MAST_API_TOKEN=paste-token-here`
* `content looks like HTML` → the archive returned an error page; retry later.
* Interrupted download → run the same command again; it resumes.

---

## D. Running the first analysis

### D1. Choose a file
Start with `data\demo\synthetic_field_epoch1.fits` (synthetic), then repeat with your own calibrated image.

### D2. Validate
```powershell
achird validate data\demo\synthetic_field_epoch1.fits
```
You should see `"status": "VALID"` plus INFO notes. `"INVALID"` (exit code 1) lists `ERROR` issues: read them; they say what is missing.
`ERROR (AdapterNotFoundError): No ACHIRD adapter recognised ...` → not a supported product; for a plain FITS image add `--adapter generic_fits`.

### D3. Inspect metadata
```powershell
achird inspect data\demo\synthetic_field_epoch1.fits
```
Check: `observatory`, `instrument`, `filter`, `unit`, `pixel_scale_arcsec` (and its `source`),
`psf_fwhm_arcsec`, `dq_status`, `data_kind`. Each value says where it came from.
`null` means unknown, and ACHIRD does not guess it.

### D4. Run the pipeline
```powershell
achird discover data\demo\synthetic_field_epoch1.fits --out runs\epoch1 --db my_candidates.db
```
*What it does:* detects and measures sources, ranks unusual ones, inspects
each candidate for artefact evidence, and registers the candidates in `my_candidates.db`.
Without `--db`, candidates go in the list that all ACHIRD tools share. Candidates in
simulated data like this go in a database in the output folder instead. This guide
uses its own file, so you can throw it away afterwards.
(Use `achird analyze` for the same thing without the database; add `--inject`
to also measure completeness, or `--crossmatch` to query catalogues online.)

### D5. Understand the terminal output
```
15:36:22 INFO    achird.pipeline: Analysing synthetic_field_epoch1.fits (SYNTHETIC-ACHIRD, SYNTHETIC)
15:36:23 INFO    achird.pipeline: Detected 396 sources; 7 selected as candidates.
{
  "outputs": { "catalog_csv": "runs/epoch1/catalog.csv", ..., "report_html": "runs/epoch1/report.html" },
  "n_sources": 396,
  "n_candidates": 7,
  "data_kind": "SYNTHETIC",
  "candidate_ids": ["AC-B1D95C222C83", ...],
  "database": "my_candidates.db"
}
```
`INFO` lines are progress. `WARNING` lines need reading (for example "background
fallback used"). An `ERROR (...)` line means the step stopped; the message
says why. Exit codes: 0 OK, 1 invalid input, 2 refused or error, 3 network.

### D6. Locate the files
Open `runs\epoch1` in File Explorer (or the VS Code sidebar). See [README §18](../README.md#18-output-directory-structure) for what each file is.

### D7. Open the report and candidate images
Double-click `runs\epoch1\report.html` (opens in your browser; it works offline). Also open
`overview.png` (numbered circles are candidates) and `cutouts\cand_001.png`
(left: image; middle: DQ flags; right: signal-to-noise).

### D8. Inspect the catalogue
Open `catalog.csv` in Excel/LibreOffice, or in VS Code. Every source is one row;
column meanings are in `run_record.json` → `column_docs`. Important columns:
`ra`, `dec`, `snr`, `segment_flux`/`aper_flux` (+ `_err`), `fwhm_over_psf`,
`elongation`, `anomaly_rank`, `rank_status`, `rule_flags`.
Excel tip: if everything is in one column, use *Data → Text to Columns → Comma*.

---

## E. Investigating candidates

### E1. List candidates and their identifiers
```powershell
achird candidates --db my_candidates.db list
```
Each row starts with the ID (`AC-…`, stable for the same file and position)
and an internal designation `ACHIRD-CAND J…` (not an official IAU name).

### E2. Show one candidate
```powershell
achird candidates --db my_candidates.db show AC-3381708120E7
```
This shows the position, file and checksum, status, all detections (with every
measurement in `row_json`), transitions and evidence (each with an `id`).

### E3. Image, measurements, anomaly score, quality flags
* Image: the cutout in `runs\epoch1\cutouts\` with the same number as in `candidates.csv`.
* Measurements: `candidates.csv` (flux, SNR, size relative to the PSF, elongation).
* **Anomaly rank** (0–100): the percentile of how unusual the source is compared with the *other sources in the same image*. It is a review priority, **not** a probability that something is new.
* Quality: `rule_flags` (e.g. `SHARPER_THAN_PSF`, `DQ_AFFECTED`, `EDGE`), and the inspection columns `review_status`, `artefact_evidence` (`NONE` / `MODERATE` / `STRONG`) and `inspection_codes`. The codes are explained in [candidate_validation.md](candidate_validation.md).

### E4. Inspect a position yourself
```powershell
achird inspect-candidate data\demo\synthetic_field_epoch1.fits --x 153.7 --y 358.5
```

### E5. Cross-match
Online (needs `[archives]` and internet):
```powershell
achird crossmatch runs\epoch1\candidates.csv --out runs\epoch1_xm --catalogs gaia_dr3,simbad,2mass --epoch 2026.4
```
`--epoch` (decimal year of the observation) lets ACHIRD move Gaia stars to
that date using their proper motion. Status per candidate and catalogue:
`MATCHED`, `AMBIGUOUS` (several possible), `NO_MATCH`, `NOT_COVERED` (catalogue does not
cover that sky), `QUERY_FAILED` (service unreachable: says nothing about the sky).
**NO_MATCH is not evidence of a new object.** Offline, with your own table:
`--catalogs "" --local mycat=path\to\table.csv` (table needs `ra` and `dec` columns in degrees).

### E6. Record validation decisions
Software may move a candidate from `SCREENED` to `VALIDATED` only if the
inspection found no artefact evidence. The evidence ID comes from `show` (E2):
```powershell
achird candidates --db my_candidates.db set-status AC-3381708120E7 VALIDATED --reason "No artefact evidence" --actor software --evidence 4
```
For a flagged candidate, look at it yourself, record what you saw, then decide:
```powershell
achird candidates --db my_candidates.db evidence AC-B1D95C222C83 --kind manual_review --summary "Cutout: single hot pixel" --actor "Your Name"
achird candidates --db my_candidates.db set-status AC-B1D95C222C83 REJECTED --reason "Hot pixel" --actor "Your Name"
```
Refusals are deliberate, for example:
`ERROR (CandidateStateError): ... VALIDATED → PUBLICATION_READY is not allowed. Allowed: ['CROSS_MATCHED', 'REJECTED', 'INCONCLUSIVE'].`
Nothing can be deleted; rejected candidates stay with their reason.

### E7. Dossier
```powershell
achird candidates --db my_candidates.db dossier AC-3381708120E7 --out dossiers
```
Writes `dossiers\AC-3381708120E7.md/.html/.pdf` with everything known about the candidate.

---

## F. Multi-observatory investigations

1. **Find the same region in another archive.** Take the candidate's `ra`/`dec`
   from `show` and search again (C1 or C3) with a different mission, e.g.
   `achird search --ra 150.1191 --dec 2.2087 --radius 1 --missions HST`.
2. **Download** as in C. Keep each mission in its own folder.
3. **Compare wavelengths:**
   ```powershell
   achird compare data\demo\synthetic_field_epoch1.fits data\demo\synthetic_field_ir.fits --mode bands --out runs\bands
   ```
   Output `association.csv`: each source with per-band flux and status
   `MEASURED`, `UPPER_LIMIT` (not detected; the flux limit is given) or `NOT_COVERED`.
4. **Compare epochs** (same instrument and filter):
   ```powershell
   achird compare data\demo\synthetic_field_epoch1.fits data\demo\synthetic_field_epoch2.fits --out runs\epochs
   ```
   Classes: `NEW_IN_EPOCH2`, `ABSENT_IN_EPOCH2`, `VARIABLE`, `STABLE`, `NOT_COVERED_IN_OTHER`.
   Mixing instruments/filters is refused unless `--allow-mixed` (then differences may be instrumental).
5. **Understand the differences** (the report lists them for each band):
   * *Wavelength*: objects can genuinely look different (dusty objects are bright in the infrared, hot stars in the UV).
   * *Resolution*: one source in a sharp image may be two in a blurrier one; ACHIRD links sources within the largest FWHM.
   * *Sensitivity*: "not detected" means fainter than that image's limit (`limit_5sigma_point`), not "absent".
   * *Epoch*: things move (proper motion, asteroids) and vary.
6. **Interpreting cross-matches:** a match is positional coincidence within the
   uncertainties (the report gives the chance-coincidence probability), not proof
   that the two are the same object.

---

## G. Generating reports

| What | Command | Output |
|---|---|---|
| Analysis report | `achird analyze FILE --out DIR` | `DIR\report.md/.html/.pdf` |
| Completeness report | `achird inject FILE --out DIR` | `DIR\validation_report.*`, completeness plot |
| Candidate catalogue | `achird candidates --db my_candidates.db report --out catalogue` | `catalogue\candidates.csv/.ecsv/.fits/.json` + `candidate_catalogue.md/.html/.pdf` |
| Single export | `achird candidates --db my_candidates.db export cands.csv` | `.csv`, `.json`, `.ecsv` or `.fits` by extension |
| Light curve / spectrum | `achird timeseries FILE --out DIR`, `achird spectrum FILE --out DIR` | `*_report.*` + PNG + CSV/JSON |

PDF files open in any PDF reader; HTML files contain their images, so you can email a single file.
CSV opens in spreadsheets; ECSV and FITS keep units and metadata (open with Python/astropy or TOPCAT).

---

## H. Troubleshooting

| Problem | You see | Fix |
|---|---|---|
| Missing dependency | `OptionalDependencyError: ... pip install achird[archives]` | `python -m pip install -e ".[archives]"` (the extra named in the message) |
| Wrong Python version | `requires a different Python: 3.10 not in '>=3.11'` | install 3.12; recreate the venv with `py -3.12 -m venv .venv` |
| Several Pythons | `achird` works in one terminal but not another | activate the venv (B6); `where python` (CMD/PowerShell) should point into `.venv` |
| Command not found | `'achird' is not recognized` | activate the venv, or use `python -m achird.cli ...` |
| Invalid file | `AdapterNotFoundError` / `UnsupportedProductError` | use a calibrated product (C1 step 4); or `--adapter generic_fits` |
| Corrupt file | `IntegrityError` / FITS read errors | re-download; `achird verify FILE` |
| Missing metadata | `WCS-MISSING`, `UNIT-MISSING` warnings | expected for some products; sky coordinates/cross-match are then unavailable |
| Archive access | `Access denied (403)` | proprietary; token only if entitled (C3) |
| Network | `ERROR (...) If this is a network problem…`, exit 3 | check internet/proxy; retry; catalogue results are cached in `.achird\cache` |
| Out of memory | `MemoryError` or the computer becomes very slow | analyse a single detector (`_cal`/`_flt`) instead of a big mosaic; close other programs; 16 GB+ for large mosaics |
| Failed download | `Download failed after 3 retries` | rerun the same command (it resumes) |
| Wrong usage | `achird: error: the following arguments are required: --out` | read `achird COMMAND --help`; paths with spaces need quotes: `"C:\My Data\file.fits"` |
| Writes refused | `Refusing to write outputs into the folder that holds the input data` | choose an `--out` folder outside `data\raw` (raw data stays untouched) |
| Refusal to classify | `ScientificGuardError` | this is intentional: the evidence rules are explained in the message |

Still stuck? Open an issue on GitHub (*Issues → New issue → Bug report*) with
the command, the full output with `-v`, `achird doctor` output and your OS.
Do **not** attach proprietary data or tokens.
