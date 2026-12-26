# Testing

```bash
python -m pip install -e ".[dev,archives,transient-hunter]"
python -m pytest -q                 # offline suite (live tests excluded by default)
python -m pytest -q -m "not slow"   # skip the full demo
python -m pytest -q -m roman        # needs the [roman] extra
python -m pytest --cov=achird       # coverage
ruff check src tests examples
```

| Test file | Covers |
|---|---|
| `test_core.py` | provenance, hashing, DQ dictionaries, config, vocabulary |
| `test_adapters.py` | every adapter on documented-layout fixtures; Roman via `roman_datamodels` fake products; sidecar promotion; integrity checks |
| `test_pipeline.py` | background, PSF, detection, photometry, anomaly ranking against synthetic truth |
| `test_validation.py` | matching, binomial intervals, injection-recovery, inspection of planted artefacts |
| `test_crossmatch.py` | matching statuses, proper motion, coverage, failures — with a mock fetcher |
| `test_science_modules.py` | epochs, bands, light curves, spectra, cubes |
| `test_candidates.py` | IDs, no-delete, transitions, reviewer independence, classification guards, finds of other tools, the shared database |
| `test_acquisition.py` | downloader with a fake HTTP session: resume, checksum, HTML rejection, hosts, redirects, token redaction |
| `test_cli_reports.py` | every CLI command; how sub tools are started; reports; full demo (`slow`) |
| `test_version.py` | one version number in all packages, containers and release notes |
| `test_transient_hunter.py` | the full Achird Transient Hunter cycle on synthetic catalogues and images, with false finds that it must reject; its candidates in the shared database; no TNS submission; isolation from the core (skipped without the `transient-hunter` extra) |
| `test_example_adapter.py` | the documented example adapter |

Achird Radio has its own tests in `toolbox/tests` (`.github/workflows/toolbox.yml`).

Principles: tests never use the network (archive access is mocked); synthetic
scenes have known truth; random seeds are fixed. CI runs Linux (3.11–3.13),
Windows and macOS (3.12), plus a Roman job (`.github/workflows/ci.yml`).
The marker `live` is reserved for tests against real archives; none exist yet.
