# ACHIRD 0.1.0 — development report

Date: 2026-12-12 · Owner and research direction: Emil van Dam ·
Implementation: AI-assisted software development (an AI coding assistant
working in a cloud sandbox under the owner's written mandate). All code, tests
and documentation are in this repository; the history is in the Git log of
branch `claude/eager-brown-3h5f8x`.

This report separates what was **built**, what was **verified** (with the
evidence) and what was **not verified**.

## 1. Scope delivered

| Phase | Deliverable | State |
|---|---|---|
| 1 | Audit of the three predecessor repositories (`docs/REPOSITORY_AUDIT.md`) | done |
| 2 | Data model, provenance, DQ dictionaries, adapter interface, config, logging | done |
| 3 | Roman, JWST, Hubble adapters | done (tested on documented layouts / roman_datamodels fakes) |
| 4 | Image analysis engine | done |
| 5 | Injection-recovery, artefact inspection | done |
| 6 | Catalogue cross-matching, multi-wavelength comparison | done (online queries untested here, see §4) |
| 7 | Euclid (experimental), Rubin, TESS, ESO, ALMA adapters; time-domain; spectroscopy | done |
| 8 | Candidate database, dossiers, reports | done |
| 9 | Documentation (README, 18 documents, examples) | done |
| 10 | CI, verification, release notes, this report | done; no release published |

Size: 67 Python modules (~9,200 lines) in `src/achird`, ~1,400 lines of tests.

## 2. Verification actually performed

| Check | Result |
|---|---|
| Test suite, Python 3.13 (development venv) | 107 passed, 0 failed (offline suite, including the full demo); 88 % line coverage at the previous milestone |
| Clean install, Python 3.11, `.[dev,archives]` | all passed, Roman tests skipped (extra not installed) |
| Clean install, Python 3.12, `.[dev,archives,roman]` | all passed, including `-m roman` |
| `ruff check src tests examples` | clean |
| `achird demo` end to end | ~20 s; results below |
| Every documented CLI command | run on the synthetic demo; outputs quoted in the guide come from these runs |
| `examples/python_api.py` | runs offline end to end |
| Visual check of report figures and the PDF | acceptable after fixes |

Demo results (synthetic, planted truth known):

* detection of planted objects within 5 px: 95–100 % per class;
* injection-recovery completeness ≈ 81 % (Wilson 95 %: 0.71–0.88);
* planted cosmic ray, hot pixel, bad-column star flagged MODERATE, saturated star STRONG, normal star NONE;
* planted transient → `NEW_IN_EPOCH2`; brightened star → `VARIABLE`;
* light curve: BLS period 3.1997 d (planted 3.2), depth 0.0037 (planted 0.004), one flare off-ephemeris;
* spectrum: Hα at 6562.99 Å, Na D absorption; cube velocity range −12.4 … +13.0 km/s;
* workflow guards: jumps to PUBLICATION_READY and `CONFIRMED_DISCOVERY` on synthetic data are refused.

CI (`.github/workflows/ci.yml`) is configured for Linux 3.11–3.13, Windows and
macOS 3.12 and a Roman job. Its first run happens on GitHub after push; results
were not observable from the sandbox at the time of writing.

## 3. Bugs found and fixed during verification

Clean-install testing and checking the documented commands found real defects,
all fixed with regression tests: missing `scikit-image` dependency; photutils
3.0 lacks centroid-error columns; global CLI flags before the command ignored;
duplicate validation issues; candidate selection reasons not stored; raw
tracebacks on network failures; background estimation failing on heavily
masked images; high-SNR sources silently unranked (now `rank_status`); software
able to validate a cosmic ray (policy tightened).

## 4. Not verified — read before relying on results

1. **No real archive data were analysed.** The sandbox's network blocked MAST,
   VizieR, SIMBAD, ESO and ALMA. Adapters were tested on files built to the
   documented layouts; archive search, download and online cross-matching were
   tested with mocked services only. First real-data runs may reveal layout
   differences.
2. JWST positions use the FITS-WCS approximation rather than GWCS.
3. Euclid flag bits are opaque; ESO/ALMA/CADC/IRSA/HEASARC/Euclid archive access is experimental; Rubin RSP access is not implemented.
4. No scientific result has been produced or validated with ACHIRD.

## 5. Acceptance criteria not met (and why)

| Criterion | Status |
|---|---|
| Ingestion tested on real Roman/JWST/Hubble archive files | not met — network blocked; layout fixtures used instead |
| Live archive and catalogue tests | not met — same reason; `live` marker reserved |
| Fixes in the predecessor repositories (B-01, B-02, B-06, C-01) | not done — no write access to those repositories; documented in the audit |
| Published release | intentionally not done — needs the owner's decision |
| Graphical interface | not built (CLI + HTML reports); on the roadmap |

## 6. Recommended next steps

1. Run `achird download` + `achird discover` on one public JWST `_cal`, one HST `_flc` and one TESS `_lc` file; add them (or their checksums and archive IDs) as `live` tests.
2. Apply the predecessor-repository fixes listed in the audit.
3. Add GWCS support for JWST via `stdatamodels`.
4. Review the documentation as a first-time user on Windows and record any friction.
