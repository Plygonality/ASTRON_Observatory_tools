"""ASTRON Python API walk-through (runs offline on SYNTHETIC data).

    python examples/python_api.py [output_folder]

Every value printed here comes from a synthetic scene made by
``astron.synthetic``; nothing in it is an astronomical observation.
To use real data, replace the path given to ``open_dataset`` with a
calibrated product you downloaded (see docs/click_by_click_guide.md, part C).
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

import astron
from astron.candidates import CandidateStore, record_crossmatch, record_inspection
from astron.crossmatch import crossmatch, local_catalog
from astron.pipeline import AnalysisConfig, analyze
from astron.synthetic import make_demo_dataset
from astron.validation.inspection import inspect_candidates
from astron.validation.injection import InjectionConfig, run_injection_recovery

out = Path(sys.argv[1] if len(sys.argv) > 1 else "api_example_output")
files = make_demo_dataset(out / "data")                      # synthetic FITS files + truth tables

# 1. Open a file: the adapter is chosen automatically and everything is read-only.
obs = astron.open_dataset(files["image_epoch1"])
info = obs.summary()
print("data kind:", info["data_kind"], "| instrument:", obs.instrument, "| unit:", obs.unit)
print("pixel scale [arcsec]:", obs.pixel_scale_or_none(), "| PSF FWHM [px]:", obs.resolution_fwhm_px())

# 2. Detect, measure and rank sources.
result = analyze(obs, AnalysisConfig(threshold_sigma=3.0))
print(f"{len(result.catalog)} sources, {len(result.candidates)} candidates selected for review")
print(result.candidates[["ra", "dec", "snr", "anomaly_rank", "selection_reasons"]].head())
written = result.write(out / "analysis")                     # catalogue, figures, MD/HTML/PDF report
print("report:", written.get("report_html"))

# 3. Look for artefact evidence at each candidate.
inspections = inspect_candidates(result)
for ins in inspections[:5]:
    print(f"  ({ins.x:7.1f},{ins.y:7.1f}) {ins.status}  artefact evidence: {ins.artefact_evidence}  {ins.codes}")

# 4. Measure completeness and accuracy by injecting artificial sources.
inj = run_injection_recovery(obs, InjectionConfig(n_per_trial=30, n_trials=2), baseline=result)
print("completeness:", inj["overall"])
print("flux at 50 % completeness:", inj["flux_at_50pct_completeness"])

# 5. Cross-match against a catalogue. Offline here: a local table stands in
#    for a survey catalogue. With the 'archives' extra and internet access use
#    e.g. crossmatch(result.candidates, ["gaia_dr3", "simbad"], obs_epoch=2023.5).
image = Path(files["image_epoch1"])
truth = pd.read_csv(image.with_name(image.stem + "_truth.csv"))   # planted objects (pixel positions)
stars = truth[truth["kind"] == "star"].copy()
sky = obs.wcs.pixel_to_world(stars["x"].to_numpy(), stars["y"].to_numpy())
stars["RA"], stars["DEC"] = sky.ra.deg, sky.dec.deg
spec = local_catalog("synthetic_stars", ra_cols=("RA",), dec_cols=("DEC",), default_err_arcsec=0.05)
xm = crossmatch(result.candidates, [spec], local_tables={"synthetic_stars": stars})
print(xm["summary"][["candidate_index", "catalog", "status", "separation_arcsec"]].head())

# 6. Keep an auditable record. Software may only take the steps the workflow
#    allows it: SCREENED after inspection, VALIDATED only when the inspection
#    found no artefact evidence, CROSS_MATCHED after a recorded cross-match.
#    Everything later needs a named person.
store = CandidateStore(out / "candidates.db")
ids = store.add_from_analysis(result)
summary = xm["summary"]
for cid, row_index, ins in zip(ids, result.candidates.index, inspections, strict=True):
    eid = record_inspection(store, cid, ins)                 # DETECTED -> SCREENED
    if ins.artefact_evidence == "NONE":
        store.transition(cid, "VALIDATED", "No artefact evidence in automated inspection.", "software", [eid])
        record_crossmatch(store, cid, summary[summary["candidate_index"] == row_index], transition=True)
print(store.list().groupby("status").size())
print("\nAll outputs above are from SYNTHETIC data.")
