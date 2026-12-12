# Troubleshooting

The beginner-oriented table is in the [click-by-click guide, part H](click_by_click_guide.md#h-troubleshooting). Additional cases:

| Symptom | Cause | Fix |
|---|---|---|
| Exit code 2, `ERROR (InvalidDataError): Image shape ... too small to estimate a background` | image < 16 px on a side | use a larger image |
| `Background2D` fallback noted in `run_record.json` | most of the image is masked or covered by sources | check the DQ policy (`--dq-policy`), or give `background_box` in a config file |
| `ERROR (InvalidDataError): Unknown analysis settings [...]` | typo in a config file | allowed keys are listed in the message; see `examples/config/analysis.yaml` |
| `keys [...] look like secrets` | a config file contains `token`/`password` keys | use environment variables |
| `epochs mode needs exactly two files` | `compare` default mode | give two files, or `--mode bands` |
| `Epochs differ in observatory/instrument/filter` in compare | different bands | use `--mode bands`, or `--allow-mixed` knowingly |
| Many `QUERY_FAILED` | catalogue service down or rate-limited | retry later; results are cached; use `--refresh` to bypass the cache |
| `exceed max_candidates=200` | too many candidates for online cross-matching | select candidates first |
| Roman file: `OptionalDependencyError` | `roman_datamodels` missing | `pip install -e ".[roman]"` (Python ≥ 3.11) |
| JWST coordinates differ slightly from the MAST viewer | ASTRON uses the FITS-WCS approximation, not GWCS | sub-pixel near the centre; larger near edges; see observatories.md |
| Rubin FITS warnings about HIERARCH keywords | long Rubin header keywords | harmless (shown only with `-v`) |
| PDF missing characters | font lacks a glyph | use the HTML report |

Collect for a bug report: the command, output with `-v --log-file astron.log`, `astron doctor`.
