# Python API

A complete runnable walk-through: [`examples/python_api.py`](../examples/python_api.py)
(`python examples/python_api.py out_folder`, offline, synthetic data).
All functions have docstrings: `help(achird.pipeline.analyze)`.

## Opening data
```python
import achird
obs = achird.open_dataset("file.fits")            # adapter auto-detected
obs = achird.open_dataset("file.fits", adapter="hubble", chip=2)   # force adapter, choose the second chip
[a.describe() for a in achird.list_adapters()]
```
`open_dataset(path, adapter=None, **options) -> Observation | LightCurve | Spectrum1D | SpectralCube`

`Observation`: `science` (read-only), `uncertainty`, `stddev()`, `dq`, `dq_dictionary`,
`wcs`, `has_celestial_wcs`, `pixel_to_world(x, y)`, `world_to_pixel(ra, dec)`,
`pixel_scale_or_none()`, `resolution_fwhm_px()`, `unit`, `data_kind`, `provenance`, `issues`, `summary()`.

## Image analysis
```python
from achird.pipeline import AnalysisConfig, analyze
from achird.anomaly.ensemble import AnomalyConfig
res = analyze(obs, AnalysisConfig(threshold_sigma=3.0, dq_policy="DEFAULT", anomaly=AnomalyConfig(top_n=25)))
res.catalog, res.candidates, res.run_record
res.write("runs/x")                               # files; returns {name: path}
```
`analyze(source, config=None, output_dir=None, adapter=None) -> AnalysisResult`.
Config from a file: `achird.core.config.analysis_config(load_config_file("analysis.yaml"))`.

## Validation
```python
from achird.validation.inspection import inspect_candidates, inspect_position
from achird.validation.injection import InjectionConfig, run_injection_recovery
inspections = inspect_candidates(res)            # list[InspectionResult]: status, artefact_evidence, codes, evidence
ins = inspect_position(obs, x=120.0, y=88.5)
rep = run_injection_recovery(obs, InjectionConfig(n_per_trial=40, n_trials=3, seed=1234), baseline=res)
```

## Cross-matching
```python
from achird.crossmatch import crossmatch, MatchSettings, custom_vizier, local_catalog, CATALOGS
xm = crossmatch(res.candidates, ["gaia_dr3", "simbad"], obs_epoch=2024.3, settings=MatchSettings(n_sigma=3))
xm["summary"]          # one row per candidate × catalogue: status, separation_arcsec, p_chance, ...
xm["counterparts"]; xm["queries"]
crossmatch(res.candidates, [custom_vizier("J/ApJS/247/44/table1")])          # any VizieR table
crossmatch(res.candidates, [local_catalog("mine")], local_tables={"mine": my_dataframe})  # offline
```

## Multi-wavelength and epochs
```python
from achird.multiwavelength.compare import associate, compare_epochs, difference_image
table = associate([res_optical, res_ir], labels=["optical", "infrared"])   # MEASURED / UPPER_LIMIT / NOT_COVERED
changes = compare_epochs(res_epoch1, res_epoch2, n_sigma=5.0)              # NEW_IN_EPOCH2, VARIABLE, ...
diff, info = difference_image(obs1, obs2)                                  # needs the [align] extra if grids differ
```

## Light curves, spectra, cubes
```python
from achird.time_domain.analysis import analyze_lightcurve, read_csv_lightcurve, TimeSeriesConfig
ts = analyze_lightcurve(achird.open_dataset("tess_lc.fits"))   # lomb_scargle, bls, events, metrics
from achird.spectroscopy.analysis import analyze_spectrum, cube_moments
sp = analyze_spectrum(achird.open_dataset("x1d.fits"))         # lines with identifications
mom = cube_moments(achird.open_dataset("cube.fits"))           # moment0/1/2, velocity range
```

## Candidates
```python
from achird.candidates import CandidateStore, Find, default_db, from_table, record_crossmatch, record_inspection
store = CandidateStore(default_db())     # the database that all ACHIRD tools share; or any file name
ids = store.add_from_analysis(res)
eid = record_inspection(store, ids[0], inspections[0])
store.add_evidence(ids[0], "manual_review", "Looked at cutout: stellar", {"by": "me"}, actor="Your Name")
store.transition(ids[0], "VALIDATED", "reviewed", actor="Your Name", evidence_ids=[eid])
store.classify(ids[0], "KNOWN_ASTRONOMICAL_OBJECT", "Gaia match", actor="Your Name", evidence_ids=[...])
store.list(status="VALIDATED"); store.history(ids[0]); store.export("cands.ecsv")

# finds of another tool or script
store.add(from_table("alpha.ecsv", "Very steep spectrum", "alpha < -1.3", observatory="LOFAR"), "my script", "run 1")
store.add([Find(key="pulse:9.0", reason="Short pulse", data_kind="UNVERIFIED", source_file="beam.fil", source_sha256=sha, snr=12.0)], "my script", "run 1")
```

## Acquisition (network)
```python
from achird.acquisition.archives import mast_search, mast_products, obscore_search
from achird.acquisition import download, verify_download
obs_table = mast_search(53.16, -27.78, radius_arcmin=2, missions=("JWST",))
prods = mast_products(obs_table["obsid"][:1])
rec = download(prods["download_url"][0], "data/raw", archive="mast", expected_size=int(prods["size"][0]))
verify_download(rec.path)
```

## Reports
`achird.reporting.reports`: `write_injection_report`, `write_timeseries_report`,
`write_spectrum_report`, `write_cube_report`, `write_crossmatch_report`,
`write_dossier(store, cid, out)`, `write_candidate_catalogue_report`.
`achird.reporting.document.Document` builds custom reports (`h`, `p`, `warn`, `kv`, `table`, `image`, `write(out, stem)`).

## Workflows
`achird.workflows.discover(path, out, db=..., crossmatch_catalogs=..., inject=...)`,
`achird.workflows.run_demo(out)`, `achird.workflows.doctor()`.
