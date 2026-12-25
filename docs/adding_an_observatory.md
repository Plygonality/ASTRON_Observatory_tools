# Adding an observatory

A complete, tested example is in
[`examples/adapters/example_survey_adapter.py`](../examples/adapters/example_survey_adapter.py)
(test: `tests/test_example_adapter.py`).

## Steps

1. **Read the mission's data handbook.** Note extension names, units (`BUNIT`), uncertainty type (σ, variance, inverse variance), DQ bit definitions, WCS type and which products are calibrated.
2. **Create `src/achird/adapters/<name>.py`** with a subclass of `ObservatoryAdapter`:
   * `name`, `observatory`, `status` (start with `EXPERIMENTAL`), `supported_products`, `limitations`, `requires_extra`.
   * `identify(path) -> float` — confidence 0–1 from filename and header. **Must never raise.**
   * `open(path, **options)` — use `fits_common.open_fits` (computes the checksum and verifies the file did not change) and `generic_fits.build_image_observation` for images; for spectra or light curves, build `Spectrum1D`/`LightCurve`.
   * Refuse unsupported products with `UnsupportedProductError` and say which product to use instead.
3. **DQ dictionary.** If the mission documents its bits, add a `DQDictionary` in `core/dq.py` with a category per bit (exclusion / condition / reference) and a citation. Otherwise leave it `None` (opaque bits).
4. **Register it.** Call `register(MyAdapter())` at the end of the module and add the module to `_ensure_builtin()` in `adapters/base.py`.
5. **Fixture and tests.** In `tests/conftest.py`, write a small file with the real extension names, keywords and units, filled with synthetic pixels. Test identification, refusal of other products, units, uncertainty conversion, DQ interpretation and WCS. Mark tests that need an optional package with `pytest.importorskip`.
6. **Be honest in `describe()`.** List what was not tested (especially "not yet tested on archive downloads").
7. **Docs.** Add a row to [observatories.md](observatories.md).

## Checklist

- [ ] no values guessed: unknown → `None` with a note
- [ ] variance converted to standard deviation (`uncertainty_type`)
- [ ] arrays read-only; original file never modified
- [ ] `data_kind` from `classify_kind()` (never from the filename)
- [ ] `ruff check` and `pytest` pass offline
