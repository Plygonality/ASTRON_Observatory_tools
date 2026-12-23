# ASTRON 0.2.0 (alpha) — release notes

**Status: alpha, not yet published as a GitHub release.**

ASTRON reads calibrated data from Roman, JWST, Hubble, TESS, Rubin, ESO, ALMA,
Euclid (experimental) and generic FITS into one provenance-tracked model; detects,
measures and ranks sources; checks candidates for artefacts; measures
completeness by injection-recovery; cross-matches with Gaia, SIMBAD and other
catalogues; compares bands and epochs; analyses light curves, spectra and cubes;
and keeps an audited candidate catalogue with reports in MD/HTML/PDF/CSV/ECSV/FITS/JSON.

New in 0.2.0: [Transient Hunter](src/astron/transient_hunter/README.md), an optional unattended transient search in
public Roman WFI source catalogues. It drafts TNS reports and never submits them.

Highlights: one-command offline demo (`astron demo`), a beginner's
[click-by-click guide](docs/click_by_click_guide.md), enforced scientific-integrity rules.

Known limitations: not yet run on archive downloads (see
[development report §4](docs/development_report.md#4-not-verified--read-before-relying-on-results));
Transient Hunter not yet run against live MAST, TNS, SIMBAD or Gaia;
JWST uses the FITS-WCS approximation; non-MAST archives experimental; no GUI.

Requirements: Python 3.11–3.13. Install: `pip install -e ".[archives]"`.
Full list of changes: [CHANGELOG.md](CHANGELOG.md).

Developed with AI assistance under the direction of Emil van Dam.
