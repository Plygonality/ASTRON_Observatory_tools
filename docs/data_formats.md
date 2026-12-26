# Data formats

## Inputs
| Format | Read by | Notes |
|---|---|---|
| FITS (`.fits`, `.fits.gz`) | all FITS adapters (astropy) | memory-mapped where possible, copied into read-only arrays |
| ASDF (`.asdf`) | `roman` (roman_datamodels) | needs the `[roman]` extra |
| CSV light curves | `read_csv_lightcurve` | columns `time`, `flux`, `flux_err` (configurable) |
| Legacy NPZ scenes | `synthetic` | from the three predecessor projects; always SYNTHETIC |

## Acquisition sidecar `<file>.achird.json`
Written by `achird download`: `url` (tokens redacted), `archive`, `archive_id`,
`sha256`, `nbytes`, `format`, `utc`, `resumed`, `achird_version`,
`expected_checksum`, `checksum_verified`, `access_rights`, `query`. A file is
labelled `OBSERVATION` only if a sidecar is present **and** its sha256 matches the file.
`manifest.jsonl` in the download folder has one such record per line.

## Analysis outputs
| File | Format | Content |
|---|---|---|
| `catalog.csv/.ecsv/.fits` | table | every source; ECSV/FITS keep units and metadata (`ASTSRC`, `ASTSHA`, `ASTKIND`, `ASTUNIT` in FITS) |
| `candidates.csv/.ecsv` | table | selected candidates + `review_status`, `artefact_evidence`, `inspection_codes` |
| `inspection.json` | JSON | evidence per candidate (code, severity, message, value, threshold) |
| `run_record.json` | JSON | input file + sha256, observation summary, settings, PSF, background method, DQ policy, versions, `column_docs` |
| `report.md/.html/.pdf` | document | human-readable report |

## Catalogue cache
`$ACHIRD_CACHE_DIR` (default `~/.achird/cache/catalogs`): one ECSV per query plus
a JSON with service, catalogue id, position, radius and UTC.

## Candidate database (SQLite)

One file for all ACHIRD tools: `~/.achird/candidates.db`, or the file in `ACHIRD_DB`. The IDs come from the checksum of the source file and the position in it. For finds of the sub tools, a short key such as `transient:RA:DEC` takes the place of the pixel position, and `x` and `y` are empty. A single radio pulse has no position: only the direction of the telescope is known, and it is in the measurements (`row_json`).

| Table | Content |
|---|---|
| `candidates` | id, designation, position, source file + sha256, observatory/instrument/filter, data kind, status, scientific class, rank, SNR, flags, selection reason |
| `detections` | every detection of the candidate (run id, measurements as JSON) |
| `transitions` | from → to, actor, reason, evidence ids, UTC |
| `evidence` | kind (`inspection`, `injection_recovery`, `crossmatch`, `manual_review`, `independent_review`, `external_reference`, …), actor, summary, JSON payload |
| `classifications` | scientific class history with justification |
| `notes` | free-text notes |
| `meta` | schema version |

`DELETE` is blocked by triggers. Open with any SQLite tool (e.g. *DB Browser for SQLite*) read-only.

## Candidate exports
`achird candidates export file.{csv,json,ecsv,fits}`; `candidates report` writes all four.
