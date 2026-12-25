# Glossary

| Term | Meaning |
|---|---|
| Adapter | ACHIRD module that reads one observatory's files into the common data model |
| Anomaly rank | 0–100 within-image percentile of how unusual a source's measurements are; not a probability |
| Aperture photometry | flux summed inside a circle |
| ASDF | Advanced Scientific Data Format, used by Roman |
| Artefact | a feature produced by the instrument or processing, not the sky |
| BLS | box least squares: periodic transit search |
| Calibrated product | pipeline output in physical or count-rate units with artefacts flagged (`_cal`, `_flt`, `_i2d`, …) |
| Candidate | a detection selected for human review |
| Completeness | fraction of real sources recovered at a given flux |
| Cross-match | finding catalogue entries near a position within uncertainties |
| Data kind | OBSERVATION, UNVERIFIED, SIMULATION or SYNTHETIC |
| Dossier | report with everything recorded about one candidate |
| DQ | data quality: per-pixel bit flags |
| Epoch | the date of an observation; also the reference date of catalogue positions |
| Evidence | a recorded result (inspection, cross-match, review, …) attached to a candidate |
| FITS | Flexible Image Transport System, the standard astronomy file format |
| FWHM | full width at half maximum |
| ICRS | International Celestial Reference System (the RA/Dec frame used) |
| Injection-recovery | testing detection by adding artificial sources |
| Lomb-Scargle | periodogram for unevenly sampled data |
| MAST | Mikulski Archive for Space Telescopes |
| ObsCore / TAP | IVOA standards for querying observation archives |
| Provenance | where data came from and what was done to it |
| PSF | point spread function |
| Sidecar | the `.achird.json` file written next to a downloaded file |
| SNR | signal-to-noise ratio |
| Upper limit | the brightest flux a non-detected source could have |
| UNVERIFIED | a file whose origin ACHIRD cannot prove (no matching sidecar) |
| WCS | world coordinate system: pixel ↔ sky mapping |
