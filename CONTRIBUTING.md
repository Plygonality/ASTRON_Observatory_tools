# Contributing to ACHIRD

Thank you for helping. ACHIRD is owned and directed by Emil van Dam; changes
are reviewed for correctness **and** scientific integrity.

## Set up

```bash
git clone https://github.com/Plygonality/ACHIRD_Skywatch.git
cd ACHIRD_Skywatch
python -m venv .venv
```

Activate the environment (Windows PowerShell: `.venv\Scripts\Activate.ps1`;
macOS/Linux: `source .venv/bin/activate`), then:

```bash
python -m pip install -e ".[dev,archives,transient-hunter]"
python -m pytest
ruff check src tests
```

Achird Radio in `toolbox/` is a second package with its own tests. It has the same version number as ACHIRD:

```bash
python -m pip install -e . -e "./toolbox[all,dev]"
cd toolbox
python -m pytest -n auto
ruff check src tests docs benchmarks
python docs/generate.py     # after changing a public function or an archive
```

The rules below hold for both packages.

## Rules for every change

1. **Tests run offline.** Mock archive and catalogue services (see
   `tests/test_acquisition.py`, `tests/test_crossmatch.py`). Tests that need
   the network are marked `@pytest.mark.live` and are not run in CI.
2. **Never present synthetic or simulated data as an observation.** Fixtures
   that imitate an archive layout must say so in their headers or docstrings.
3. **Every reported number says how it was obtained** (`MEASURED`, `DERIVED`,
   `INFERRED`, `CLASSIFIED`, `COPIED`) and in which unit.
4. **Missing is missing.** Do not substitute defaults for absent metadata
   without recording the source of the default.
5. **Wording.** No "discovery", "new object" or "confirmed" unless the
   candidate workflow's guards allow it. An anomaly rank is not a probability.
6. **Adding an observatory**: follow `docs/adding_an_observatory.md`.
7. **Style**: `ruff check` clean; type hints on public functions; docstrings
   that state units, assumptions and limitations.

## Commit messages

Short imperative summary line, then what and why. Mention AI assistance if
code was generated with an AI tool.

## Releasing

ACHIRD, Achird Radio and Achird Transient Hunter have one version number and one release. Change the number (`tests/test_version.py` checks all the places), `CHANGELOG.md` and `RELEASE_NOTES.md` in one pull request, and run `uv lock` in `toolbox/`. Merging it into `main` publishes the release: `.github/workflows/release.yml` builds and tests the Windows packages, creates the tag `vX.Y.Z` and attaches the files. The pull request runs the same steps, except for publishing.

To publish a version again under the same number, merge the change first. Then open *Actions*, *Release*, *Run workflow*, and tick *replace*. The old files are gone after that, so say in `RELEASE_NOTES.md` what changed.
