# API reference

Made by `docs/generate.py` from the source. Docstrings give units, assumptions and limits; read them with `help(...)`.

## `achird_radio.core`

### `core.cache`

Content-addressed cache for query results and intermediate products.

- `cache_root()`
- `key_for(**parts)`
- class `TableCache`: Tables stored as ECSV, which keeps units and metadata, with a JSON file describing the query.
  - `.get(self, key)`
  - `.put(self, key, table, **describe)`
  - `.fetch(self, key, make, refresh=False, **describe)`

### `core.contracts`

Input and output contracts.

- class `Column`
- class `Schema`
  - `.validate(self, table, convert=True)`: Return a table that satisfies the schema, or raise :class:`InvalidDataError`.
  - `.markdown(self)`
- `require_array(name, a, ndim=None, shape=None, finite=False)`: Convert to an array and check its rank, shape (`None` matches any length) and finiteness.
- `require_positive(**values)`

### `core.convert`

Conversion between Measurement Sets, FITS and CASA images.

- `casa_image_to_fits(src, dst, overwrite=False)`
- `fits_to_casa_image(src, dst)`
- `ms_to_uvfits(ms, dst, datacolumn='corrected', overwrite=False)`
- `uvfits_to_ms(src, ms)`
- `asdm_to_ms(asdm, ms, with_pointing_correction=True)`
- `fitsidi_to_ms(files, ms)`

### `core.errors`

Exceptions. They extend the :mod:`achird` hierarchy, so `except AchirdError` catches everything raised on purpose.

- class `AuthenticationRequired`: The archive needs credentials that were not supplied, or refused the ones it was given.
- class `ConvergenceError`: An iterative solver did not converge and the caller asked for that to be an error.
- class `ExternalToolError`: An external program (WSClean, DP3, AOFlagger, ...) is missing or failed.
- `container_only(package)`: True for a package that PyPI does not offer for this system, so that it needs the container.
- class `MissingDependency`: An optional Python package is needed for this feature.
- `need(module, extra=None, purpose='')`: Import an optional module, or raise :class:`MissingDependency` naming the extra that provides it.

### `core.external`

Run external programs natively or in a container, with a full record of what was run.

- `container_path(path)`: Where a Windows folder appears in the container: `C:\data\x` becomes `/c/data/x`.
- `container_argument(arg)`: Translate the Windows paths within an argument, such as `msin=C:\data\x.ms`.
- class `ToolResult`
  - `.to_dict(self)`
- class `ToolRunner`
  - `.from_environment(cls)`
  - `.wrap(self, command, cwd, mounts=(), network=False)`: The full command line. Without `network` a Docker container has no connection to the outside.
  - `.available(self, program)`: True when the program starts. A binary that is present but cannot load its libraries is not available.
  - `.version(self, program, pattern='(\\d+(?:\\.\\d+)+)')`
  - `.run(self, command, *, cwd=None, mounts=(), log=None, timeout=None, check=True)`: Run a command. Its output goes to `log`; on failure the last lines are part of the exception.

### `core.image`

Radio images and cubes: FITS input and output with beam, frequency and unit handling.

- class `Beam`: Gaussian beam: FWHM axes in arcsec and position angle in degrees, north through east.
  - `.sr(self)`
  - `.covariance(self)`: Covariance matrix (arcsec²) in (east, north) coordinates.
  - `.from_covariance(cls, c)`
  - `.deconvolve(self, other)`: The Gaussian that, convolved with `other`, gives this one; `None` if there is none.
- class `RadioImage`
  - `.is_cube(self)`
  - `.pixel_scale(self)`: (x, y) pixel size in arcsec.
  - `.pixel_area(self)`
  - `.pixels_per_beam(self)`
  - `.synthetic(self)`
  - `.require_beam(self)`
  - `.require_freq(self)`
  - `.replace(self, **kw)`
  - `.write(self, path, history=None, overwrite=True)`
- `read_image(path, stokes=0, hdu=None, memmap=True)`: Open a FITS image or cube. `stokes` picks one plane by index, or by name such as `"Q"`.
- `make_wcs(ra, dec, npix, cell_arcsec, projection='SIN')`: Tangent-point WCS with north up and east left. The reference pixel is `npix // 2 + 1`, as WSClean uses.
- `gaussian_kernel(cov_arcsec2, wcs, truncate=5.0)`: Unit-peak Gaussian on the pixel grid, for a covariance in (east, north) arcsec².
- `convolve_to_beam(img, target)`: Convolve an image to a larger beam. The result stays in Jy/beam of the new beam.
- `common_beam(beams)`: Smallest beam all given beams can be convolved to (radio-beam's algorithm), padded by 0.1 % for round-off.
- `write_planes(path, like, planes, history=None)`: Write a cube channel by channel, so that a cube larger than memory can be made. `like` supplies the header, the shape and the frequencies.

### `core.ms`

Measurement Set access in bounded memory, and a simulator for tests.

- class `MSInfo`
  - `.n_ant(self)`
  - `.max_baseline(self)`
  - `.resolution_arcsec(self, spw=0)`: Approximate resolution λ/B_max at the highest frequency.
  - `.summary(self)`
- class `VisBlock`: A block of rows. `vis` has shape (row, chan, corr); `weight` and `flag` match it.
  - `.good_weight(self)`: Weights with flagged and non-finite samples set to zero.
- `info(path)`
- `iter_blocks(path, column='DATA', spw=0, field=0, max_bytes=None, where=None, per_baseline=False)`: Read a Measurement Set block by block.
- `write_column(path, column, blocks)`: Write `(rows, values)` blocks to a column. A data column that does not exist yet is created from `DATA`.
- `radec_to_lmn(ra, dec, ra0, dec0)`: Direction cosines `(l, m, n - 1)` relative to a phase centre. All angles in degrees.
- `uvw_from_antennas(pos_itrf, time_mjd_s, ra, dec)`: Antenna `(u, v, w)` in metres with shape (time, ant, 3). A baseline's uvw is `antenna2 - antenna1`.
- `spiral_array(n_ant, max_radius_m, lat_deg=52.9, lon_deg=6.87, seed=1)`: ITRF positions of a made-up log-spiral array. It is not a real station layout.
- class `SimConfig`
- `simulate_ms(path, cfg, model=None, gains=None)`: Write a synthetic Measurement Set with XX, XY, YX and YY.
- `simulated_layout(cfg)`: `(positions, times, ant1, ant2, time_index, uvw)` for a simulation: cross-correlations only, time-ordered.

### `core.parallel`

Chunk planning and parallel maps for data larger than memory.

- `available_memory()`: Memory this process may use, in bytes. Honours a cgroup limit, as set for batch jobs and containers.
- `plan_chunks(n, bytes_per_item, memory_fraction=0.25, max_bytes=None, multiple_of=1, workers=1)`: Split `n` items so that `workers` simultaneous chunks fit in the memory budget.
- `pmap(func, items, backend='threads', workers=None)`
- `iter_image_tiles(shape, tile, overlap=0)`: Yield `(padded, core)` slices. Results computed on the padded tile are kept only inside the core.
- `split_evenly(n, parts)`

### `core.provenance`

Run records: what went in, which settings and software were used, and what came out.

- `digest(path, *, full=True)`: Identify a file or directory. `full=False` hashes names, sizes and times only, for very large Measurement Sets.
- `versions()`
- class `RunRecord`: Context manager that writes `<name>.run.json` when a step ends, whether it succeeded or failed::
  - `.add_input(self, path, full=True)`
  - `.add_output(self, path, full=True)`
  - `.add_tool(self, result, version=None)`
  - `.metric(self, **values)`

### `core.simulate`

Synthetic images and cubes with beam-correlated noise, for tests, examples and the synthetic mode of the workflows. Everything made here is marked as synthetic.

- `noise_image(ra, dec, npix, cell_arcsec, beam, sigma, freq_hz=144000000.0, seed=0, projection='SIN')`: Gaussian noise with rms `sigma` (Jy/beam) and the correlation of the beam. A frequency array gives a cube with independent channels.
- `convolve(model_jy_pixel, img)`: Convolve a model in Jy/pixel (2-D or channel by channel) with the beam of an image; the result is in Jy/beam.
- `rotating_disc(img, velocity_kms, flux_jy_kms, scale_arcsec, v_rot, v_sys, inclination_deg, pa_deg, dispersion_kms=10.0, turnover_arcsec=10.0)`: Line cube (Jy/beam) of a thin exponential disc with a rotation curve `v_rot·(2/π)·atan(r/turnover)`. `pa_deg` is the position angle of the receding side.

### `core.units`

Radio unit conversions with the conventions written down.

- `beam_solid_angle(bmaj_arcsec, bmin_arcsec)`: Solid angle of a Gaussian beam in steradian, from FWHM axes in arcsec.
- `pixels_per_beam(bmaj_arcsec, bmin_arcsec, pixel_area_arcsec2)`
- `jybeam_to_kelvin(s_jybeam, freq_hz, bmaj_arcsec, bmin_arcsec)`
- `kelvin_to_jybeam(t_k, freq_hz, bmaj_arcsec, bmin_arcsec)`
- `scale_flux(s, freq_from, freq_to, alpha)`: Scale a flux density between frequencies: `S ∝ ν^alpha`.
- `freq_to_velocity(freq_hz, rest_hz, convention='radio')`: Velocity in m/s. The frame is that of the input frequencies; no frame correction is applied.
- `lambda_squared(freq_hz)`

## `achird_radio.data_access`

### `data_access.apertif`

Apertif data releases through the ASTRON VO: imaging DR1 and DR2, time-domain DR1 and DR2.

- `products(kind, *, target=None, radius_deg=0.5, obsid=None, beam=None, release='dr1', valid_only=False, tap=None, top=None, **kw)`: Products by position (centre of the compound beam), observation or compound beam. `accref` is the download address; visibilities are staged on request instead.
- `hi_cube(target, velocity_km_s, *, radius_deg=0.5, release='dr1', tap=None, **kw)`: The HI cube to use for an object at `velocity_km_s` (optical convention, cz).
- `calibrators_for(obsid, beam, release='dr1', tap=None)`: Flux-calibrator visibilities used for one beam of an observation.
- `frb_files(frb=None, *, release='dr1', beam=None, tied_array_beam=None, tap=None, maxrec=50000, **kw)`: Filterbank files of the pointings in which Apertif detected an FRB, for example `frb_files("20190709A")`.
- `download(table, dest, **kw)`: Download the files of a table made by :func:`products` or :func:`frb_files`. Visibilities have no download address: they are on tape, and the ASTRON help desk stages them.

### `data_access.astron_vo`

Collections in the ASTRON VO (https://vo.astron.nl), a GAVO DaCHS data centre.

- class `Collection`
- `client(**kw)`
- `get(key)`
- `find_tables(pattern, tap=None)`: Tables at vo.astron.nl whose name or description contains `pattern`.
- `catalog(collection, target, radius_deg, *, kind='sources', where=None, standard=True, tap=None, **kw)`: Catalogue entries around a target, in the standard source schema unless `standard=False`.
- `to_standard(t, c)`: Rename and convert a PyBDSF-style catalogue to :data:`~achird_radio.core.contracts.SOURCE_SCHEMA`.
- `images(collection, target, radius_deg, tap=None, **kw)`: Image products that cover or lie near a target. `accref` is the download address.

### `data_access.catalogs`

Survey catalogues from VizieR, IRSA, SDSS, SIMBAD and NED.

- class `RadioCatalog`
- `vizier(table, target, radius_deg, *, columns=None, tap=None, ra_col='RAJ2000', dec_col='DEJ2000', **kw)`: Cone search on any VizieR table with decimal positions, for example `"II/246/out"`.
- `survey(key, target, radius_deg, **kw)`: A radio catalogue from :data:`RADIO`, or an optical, infrared or X-ray one from `achird.crossmatch`.
- `radio_fluxes(t, key)`: `ra`, `dec`, `total_flux`, `e_total_flux` (Jy) and `freq` (MHz) from a table made by :func:`survey` for one of the :data:`RADIO` catalogues.
- `irsa(table, target, radius_deg, *, tap=None, **kw)`: Cone search on an IRSA catalogue, for example `allwise_p3as_psd`.
- `simbad(target, radius_deg, *, tap=None, **kw)`
- `ned(target, radius_deg, *, tap=None, **kw)`

### `data_access.lofar_surveys`

LOFAR Surveys releases (https://lofar-surveys.org): cutouts, catalogues and release pages.

- class `Release`
- `get(key)`
- `cutout_url(target, size_arcmin, release='lotss_dr3', low_resolution=False)`: Address of a FITS cutout. `low_resolution` selects the 20 arcsec images instead of the 6 arcsec ones.
- `cutout(target, size_arcmin, dest, release='lotss_dr3', low_resolution=False, session=None)`: Download a FITS cutout and check that it is one. The service reports positions without data as an error page.
- `catalog(target, radius_deg, release='lotss_dr3', **kw)`

### `data_access.lta`

LOFAR Long Term Archive: finding data, staging them from tape with StageIT, and downloading them.

- class `Surl`
- `parse_surl(url)`: Read site, project, SAS ID and sub-band from a storage address (`srm://...`).
- `read_surls(path)`: Read a text file with one address per line. Duplicates are dropped, comments and empty lines skipped.
- class `StageIT`: Client for ASTRON's staging service.
  - `.stage(self, surls)`: Ask for files to be copied from tape to disk. Returns the request number.
  - `.release(self, surls)`: Release files that have been downloaded, so the disk space can be used by others.
  - `.status(self, request_id)`
  - `.wait(self, request_id, poll_s=120.0, timeout_s=7 * 86400, on_update=None, sleep=time.sleep)`: Wait until a request has ended. `partial success` is returned, not raised: some files are then missing.
- `read_macaroon(path)`: Read a macaroon from a plain text file or an rclone configuration (`bearer_token = ...`).
- `download_staged(webdav_list, macaroon, dest, parallel=4, session_factory=None)`: Download staged files with the WebDAV list and macaroon that StageIT provides.
- `search_correlated(project=None, *, sas_id=None, freq_range_mhz=None, limit=1000)`: Search the LTA catalogue for correlated data with ASTRON's `awlofar` client.

### `data_access.radio`

Radio archives outside ASTRON: NRAO, ALMA, CASDA, ATOA, MeerKAT, GMRT and e-MERLIN.

- `nrao_search(target, radius_deg=0.1, instrument='VLA', *, tap=None, top=2000, **kw)`: Observations in the NRAO archive. `instrument` is VLA, VLBA, GBT or ALMA.
- `alma_uid(uid)`: Normalise a UID: `uid___A001_X1_Xb` becomes `uid://A001/X1/Xb`.
- `alma_search(target=None, radius_deg=0.05, *, mous=None, project=None, band=None, public=True, science=True, freq_ghz=None, tap=None, **kw)`: Search the ALMA archive. One row is one spectral window of one source in one MOUS.
- `alma_mous(table)`: Summarise a search per MOUS: the unit that ALMA calibrates, images and delivers together.
- `alma_files(mous, kind='product', client=None)`: Files of a MOUS from DataLink. `kind`: product (FITS images), raw (ASDMs), auxiliary (scripts, calibration tables) or all.
- `alma_download(files, dest, **kw)`
- `casda_search(target, radius_deg=0.2, *, product=None, released_only=True, tap=None, top=5000, **kw)`: ASKAP products in CASDA.
- `casda_download(table, dest, username=None, client=None)`: Stage and download CASDA files with an OPAL account. The password is asked for by astroquery and not stored here.
- `atoa_search(target, radius_deg=0.2, *, tap=None, top=5000, **kw)`: ATCA, Parkes and Mopra observations. The archive is moving to CASDA; if this service is gone, use :func:`casda_search`.
- `meerkat_open(rdb_url, **kw)`: Open a MeerKAT observation with katdal, from the tokenised link that the archive portal copies to the clipboard.
- `portal(archive)`: How to get data from an archive that has no programmatic interface.
- `visibilities_to_ms(files, ms)`: Convert downloaded visibilities to a Measurement Set, choosing the converter from the kind of file.

### `data_access.registry`

Every supported archive in one table.

- class `Archive`
- `get(key)`
- `obscore_archives()`

### `data_access.retrieve`

Bulk retrieval: verified, resumable downloads with a limit per host.

- `fetch(url, dest, *, archive, filename=None, session=None, bearer_token=None, **kw)`: Download one file from a registered archive.
- class `Item`
- class `BulkResult`
  - `.raise_on_failure(self)`
- `fetch_all(items, dest, *, archive, parallel=None, bearer_token=None, session_factory=None, **kw)`: Download many files. One failure does not stop the others, and running the call again continues where it stopped.
- `extract_tar(path, dest, max_bytes=None)`: Unpack an archive such as a Measurement Set in a tar file. Members that would land outside `dest` are refused.

### `data_access.space`

NASA, ESA and ESO archives. MAST goes through the sibling `achird` package, the others through TAP.

- `mast_search(target, radius_arcmin=2.0, missions=('HST', 'JWST'), product_type='image', *, observations=None, **kw)`: Observations of HST, JWST, Roman, TESS, Kepler, K2, GALEX or PS1.
- `mast_products(table, *, observations=None, **kw)`
- `mast_download(products, dest, **kw)`: Download MAST products. Proprietary files are left out unless `MAST_API_TOKEN` is set.
- `eso_search(target, radius_deg=0.1, *, product=None, instrument=None, tap=None, top=5000, **kw)`: Reduced ESO products (Phase 3), such as MUSE cubes and X-shooter spectra.
- `heasarc_search(mission, target, radius_deg=0.25, *, tap=None, **kw)`: Observations of one high-energy mission. `mission` is a key of HEASARC_TABLES or a HEASARC table name.
- `gaia_search(target, radius_deg=0.1, *, columns=None, g_max=None, table='gaiadr3.gaia_source', tap=None, **kw)`: Gaia sources. Positions are at epoch J2016.0, so propagate the proper motions before matching to data from another epoch.
- `esa_search(archive, target, radius_deg=0.1, *, tap=None, top=5000, **kw)`: ObsCore search in the ESA Hubble (`esa_hst`) or JWST (`esa_jwst`) archive, or in the Chandra archive (`chandra`).

### `data_access.tap`

TAP client with safe query building, caching, retries and truncation checks.

- `adql_name(name)`: Check a table or column name. Names such as `"II/246/out"` must be quoted already.
- `adql_string(value)`
- `adql_number(value)`
- `cone(ra, dec, radius_deg, ra_col='ra', dec_col='dec')`: ADQL condition for a circle. `ra_col` and `dec_col` are column names.
- `select(table, columns=None, where=None, top=None, order_by=None)`: Build a SELECT statement. The entries of `where` are complete conditions, joined with AND.
- class `TapClient`: Client for one service. `service` replaces the network service in tests.
  - `.service(self)`
  - `.query(self, adql, *, maxrec=None, mode='sync', refresh=False, allow_truncated=False, uploads=None, timeout_s=3600)`: Run a query and return a table with units.
  - `.tables(self, pattern=None)`: Names and descriptions of the service's tables. `pattern` is a case-insensitive substring of either.
  - `.columns(self, table)`
  - `.cone(self, table, ra, dec, radius_deg, *, ra_col='ra', dec_col='dec', columns=None, where=None, **kw)`
- `obscore_query(archive, ra, dec, radius_deg, *, product=None, instrument=None, collection=None, min_calib=None, freq_range_hz=None, public_only=False, top=None)`: ADQL for an ObsCore search. `product` is an ObsCore type such as image, cube, spectrum, visibility or timeseries.

### `data_access.unified`

One search over many archives, and a check of which services answer.

- `from_obscore(t, archive)`
- `from_mast(t)`
- `search(target, radius_deg=0.05, archives=None, *, product=None, freq_range_hz=None, top=1000, clients=None)`: Search many archives at once and return one table with the columns in :data:`COLUMNS`.
- `check(archives=None, timeout=20.0, get=None)`: Contact each service once and report whether it answers. TAP services must return a capabilities document.

### `data_access.vo`

Simple VO protocols: cone search (SCS), image access (SIAP 1 and 2), spectra (SSAP) and DataLink.

- `cone_search(url, ra, dec, radius_deg, verbosity=2, use_cache=True)`
- `image_search(url, ra, dec, size_deg, version=1, fmt='image/fits', use_cache=True)`
- `spectrum_search(url, ra, dec, diameter_deg, use_cache=True)`
- `datalink(url, semantics='#this')`: Resolve a DataLink document into its links. `semantics=None` returns all of them.
- `resolve_target(target)`: Turn a name, a coordinate string, a `(ra, dec)` pair in degrees or a SkyCoord into ICRS coordinates.

## `achird_radio.calibration`

### `calibration.averaging`

Averaging, and the smearing it causes.

- `bandwidth_smearing(radius_deg, beam_arcsec, chan_width_hz, freq_hz)`: Peak response (0 to 1) at `radius_deg` from the phase centre, for one channel.
- `time_smearing(radius_deg, beam_arcsec, interval_s)`: Average peak response at `radius_deg` for a source near the pole; an upper limit to the loss elsewhere.
- `max_averaging(radius_deg, beam_arcsec, freq_hz, max_loss=0.02)`: Largest `(channel width in Hz, interval in s)` that each lose no more than `max_loss` of the peak.
- class `Averaged`
- `average_block(b, time_factor=1, chan_factor=1)`: Weighted average over `time_factor` consecutive time steps and `chan_factor` channels.
- `average_ms(src, dst, time_factor=1, chan_factor=1, column='DATA', spw=0, field=0, max_bytes=None)`: Write an averaged copy of one spectral window and field, reading a few averaging intervals at a time.

### `calibration.dp3`

Parset builder and runner for DP3, ASTRON's streaming pre-processing and calibration pipeline.

- class `Parset`
  - `.step(self, name, type_, **options)`: Append a step. Use a double underscore for a dot: `applycal__parmdb=...`.
  - `.aoflag(self, strategy=None, memory_max_gb=None)`
  - `.average(self, time_step=1, freq_step=1, name='average')`
  - `.flag_baselines(self, baseline, name='flagbl')`
  - `.demix(self, sources, skymodel, time_step, freq_step)`: Remove bright off-axis sources (CygA, CasA, TauA, VirA) from data that still have high resolution.
  - `.gaincal(self, parmdb, sourcedb, caltype='diagonal', solint=1, nchan=0, name='gaincal', use_beam=True)`
  - `.ddecal(self, h5parm, sourcedb, mode='scalarphase', solint=1, nchan=1, name='ddecal', use_beam=True, **options)`
  - `.applycal(self, parmdb, correction, name='applycal')`
  - `.applybeam(self, name='applybeam')`
  - `.text(self)`
  - `.write(self, path)`
- `run_dp3(parset, parset_path, runner=None, log=None, mounts=())`
- `lofar_hba_preprocess(msin, msout, time_step=4, freq_step=4)`: Flag and average a raw LOFAR HBA observation: autocorrelations, AOFlagger, then averaging.

### `calibration.flagging`

RFI flagging: AOFlagger where it is installed, and a built-in SumThreshold flagger with the same approach.

- class `FlagConfig`
- `flag_dynamic_spectra(amplitude, flags=None, cfg=None)`: Flag `(baseline, time, chan)` amplitudes. Returns a boolean mask that includes the input flags.
- `flag_ms(path, cfg=None, column='DATA', spw=0, field=0, edge_channels=0, max_bytes=None, dry_run=False)`: Flag a Measurement Set baseline by baseline and add the result to its FLAG column.
- `bad_antennas(report, limit=0.8)`: Antennas with more than `limit` of their samples flagged; usually best left out of calibration.
- `run_aoflagger(path, strategy=None, column=None, threads=None, runner=None, log=None, extra=())`: Run AOFlagger on a Measurement Set. Without `strategy` it picks one from the telescope name.

### `calibration.flux_scale`

Flux-density scales of standard calibrators.

- `calibrator_flux(name, freq_hz, scale='SH12', extrapolate=False)`: Flux density in Jy. Frequencies outside the fitted range raise an error unless `extrapolate` is set.
- `nearest_calibrator(ra, dec, max_sep_deg=1.0)`: Name of the standard calibrator within `max_sep_deg` of a position, or `None`.

### `calibration.h5parm`

Calibration solutions in H5parm files, the HDF5 layout shared by DP3, LoSoTo, LINC and WSClean.

- `write_h5parm(path, sol, positions=None, directions_rad=None, solset='sol000', overwrite=False)`: Write gains as amplitude and phase tables. Failed solutions get value 1 or 0 and weight 0.
- `read_h5parm(path, solset='sol000', tables=('amplitude000', 'phase000'))`: Read amplitude and phase tables as complex gains. Axes may come in any order, and missing ones are added.

### `calibration.ionosphere`

Ionosphere and clocks: separating delay terms in phase solutions, TEC screens and Faraday rotation.

- `tec_phase(dtec_tecu, freq_hz)`
- `clock_phase(delay_s, freq_hz)`
- `ionospheric_rm(stec_tecu, b_parallel_gauss)`: Rotation measure in rad m⁻² from slant TEC and the line-of-sight field: `RM = 2.631e-13 ∫ n_e B dl` (SI).
- class `ClockTEC`
- `fit_clock_tec(phase, freq_hz, weight=None, dtec_range=(-1.0, 1.0), clock_range_s=(-2e-07, 2e-07), fit_clock=True)`: Fit a delay and a differential TEC to wrapped phases. `phase` has frequency as its last axis.
- `clock_tec_from_solutions(sol, reference=0, direction=0, **kw)`: Clock and dTEC with shape (time, ant), from gain solutions averaged over polarisations after referencing.
- `fit_tec_screen(pierce_xy_km, tec, target_xy_km, r_diff_km=10.0, beta=5 / 3, noise_tecu=0.001)`: Interpolate TEC to other pierce points by Gaussian-process regression with a Kolmogorov structure function.

### `calibration.skymodel`

Sky models: components with patches, prediction, and the BBS text format of DP3, LSMTool and WSClean.

- class `Component`
  - `.flux_at(self, freq)`
- class `SkyModel`
  - `.patches(self)`
  - `.patch(self, name)`
  - `.total_flux(self, freq)`
  - `.predict(self, uvw, freq, ra0, dec0)`: Stokes I visibilities `(row, chan)`, by direct Fourier transform.
  - `.group(self, n_patches, ref_freq=None)`: Assign components to patches around the brightest ones, for direction-dependent calibration.
  - `.write(self, path)`
  - `.read(cls, path)`: Read a BBS sky model, including the component lists that WSClean writes with `-save-source-list`.
  - `.from_catalog(cls, table, alpha=-0.7, min_flux_jy=0.0)`: Build a model from a catalogue that satisfies :data:`achird_radio.core.contracts.SOURCE_SCHEMA`.

### `calibration.solve`

Gain calibration, direction-independent and direction-dependent.

- class `SolveConfig`
- class `Solutions`: Gains with shape (time, freq, ant, dir, pol). Failed solutions are NaN.
  - `.converged_fraction(self)`
  - `.referenced(self, ant=0)`: Remove the unconstrained phase by setting the phase of one antenna to zero.
- `solve_arrays(vis, model, weight, ant1, ant2, n_ant, row_sol=None, chan_sol=None, cfg=None)`: Solve on arrays. `model` has shape (dir, row, chan, pol), or (row, chan, pol) for one direction.
- `calibrate_ms(path, sky, *, column='DATA', solint_time=1, solint_chan=0, directions=False, cfg=None, spw=0, field=0, require_converged=0.0, max_bytes=None)`: Solve for gains from a Measurement Set.
- `block_gains(sol, b, corr, direction=0)`: `(g_p, g_q)` with shape (row, chan, corr) for each row of a block, from the nearest solution in time and frequency.
- `apply_solutions(path, sol, in_column='DATA', out_column='CORRECTED_DATA', direction=0, update_flags=True, max_amp_ratio=100.0, spw=0, field=0, max_bytes=None)`: Write `V / (g_p conj(g_q))`. Samples without a usable solution are flagged, never passed through uncorrected.
- `subtract_directions(path, sky, sol, directions, in_column='DATA', out_column='SUBTRACTED_DATA', spw=0, field=0, max_bytes=None)`: Peel: subtract the given directions, each corrupted with its own gains, from the data.

## `achird_radio.imaging`

### `imaging.casa`

CASA `tclean` as a fallback for WSClean, driven by the same :class:`~achird_radio.imaging.wsclean.WSCleanConfig`.

- `tclean_arguments(ms, name, cfg, specmode='mfs', **override)`: Translate a configuration to `tclean` keywords.
- `image(ms, out_prefix, cfg, specmode='mfs', **override)`: Run `tclean` and export the restored image to `<prefix>-image.fits`.

### `imaging.mosaic`

Linear mosaics with inverse-variance weights.

- `robust_rms(a, n_iter=5)`: Noise from clipped median absolute deviations, insensitive to sources.
- `mosaic(images, responses=None, rms=None, beam=None, wcs=None, shape=None)`: Combine primary-beam corrected images. Returns the mosaic and its noise map.

### `imaging.primary_beam`

Primary-beam models and correction.

- `gaussian(radius_deg, fwhm_deg)`
- `airy(radius_deg, freq_hz, diameter_m, blockage_m=0.0)`: Power pattern of a uniformly illuminated dish, optionally with a central blockage.
- `wsrt_cos6(radius_deg, freq_hz, c=68.0)`: Classic WSRT 25 m beam before Apertif, `cos⁶(c ν r)` with ν in GHz and r in degrees inside the cosine.
- `radius_map(img, ra=None, dec=None)`: Angular distance in degrees of each pixel from the pointing centre, by default the reference position.
- `correct(img, response, cutoff=0.2)`: Divide by the beam and blank where the response is below `cutoff`. Returns the image and the noise scaling `1/response`.
- `correct_with_beam_image(image, beam, cutoff=0.1)`: Correct with a beam given as a FITS image, regridded to the image. This is the procedure for Apertif DR1.

### `imaging.quicklook`

Quick-look imaging in pure Python and C++, with ducc0's w-gridder (Arras et al. 2021, A&A 646, A58).

- `grid_image(uvw, freq, vis, weight, npix, cell_arcsec, accuracy=1e-06, threads=None)`: Adjoint transform `Σ w Re[V exp(-2πi(ul + vm + w(n-1)))]`, shape (y, x) with north up and east left; not normalised.
- `degrid(image, uvw, freq, cell_arcsec, accuracy=1e-06, threads=None)`: Predict visibilities from an image in Jy/pixel. This is the exact adjoint of :func:`grid_image`.
- class `QuickImage`
- `fit_beam(psf, cell_arcsec)`: Fit a Gaussian to the main lobe of a PSF with north up and east left.
- `image_ms(path, npix=1024, cell_arcsec=6.0, column='DATA', weighting='briggs', robust=0.0, niter=0, gain=0.1, threshold_sigma=3.0, mask=None, spw=0, field=0, max_bytes=None, accuracy=1e-05, threads=None, major_cycles=8)`: Image Stokes I from one or more Measurement Sets with the same phase centre, such as the bands of one observation.

### `imaging.selfcal`

Self-calibration: image, predict, solve, apply, repeat, until the image stops improving.

- class `Cycle`
- class `SelfCalResult`
- `selfcal(ms, out_dir, imaging, cycles=DEFAULT_CYCLES, *, column='DATA', min_improvement=0.0, solve=None, reference=0, runner=None)`: Run self-calibration on `column` and leave the best result in CORRECTED_DATA.

### `imaging.wsclean`

Typed interface to WSClean (Offringa et al. 2014, MNRAS 444, 606).

- class `WSCleanConfig`
  - `.check(self)`
  - `.arguments(self, name)`
- `suggest_geometry(ms, field_of_view_deg, pixels_per_beam=4.0, spw=0)`: Pixel scale and image size for a field of view. The size is even with only factors 2, 3 and 5, for fast FFTs.
- `preset(name, **changes)`
- class `ImagingResult`
  - `.pol(self, p)`
- `image(ms, out_prefix, cfg, runner=None, timeout=None)`: Run WSClean and collect its products. The log is written to `<prefix>-wsclean.log`.
- `predict(ms, model_prefix, cfg, runner=None)`: Fill MODEL_DATA from `<prefix>-model.fits` images.
- `stack_channels(paths, out)`: Combine per-channel WSClean images into one cube at the common beam. Empty channels become NaN planes.

## `achird_radio.source_finding`

### `source_finding.background`

Local background and noise maps.

- `rms_map(data, box, step=None, clip=3.0, n_iter=10, min_fraction=0.2)`: Background and rms in boxes of `box` pixels every `step` pixels, interpolated to every pixel.

### `source_finding.catalog`

Work on source catalogues: quality flags, systematic errors, matching and radio spectra.

- class `QualityFlag`: Bits of the `flag` column. RESOLVED and COMPLEX describe the source; the others are warnings.
- `coords(t)`
- `flag_near_bright(t, radius_arcsec, ratio=100.0)`: Flag sources within `radius_arcsec` of one that is `ratio` times brighter.
- `with_systematics(t, flux_scale=0.1, astrometry_arcsec=0.2)`: Add `e_total_flux_all`, `e_peak_flux_all`, `e_ra_all` and `e_dec_all`: fit errors combined in quadrature with systematics.
- `match(a, b, radius_arcsec, shift_arcsec=120.0)`: Mutual nearest neighbours within a radius, with an estimate of how many matches are chance.
- `spectral_index(s1, e1, nu1, s2, e2, nu2)`: Two-point spectral index with S ∝ ν^α and its 1σ error, from the fractional flux errors.
- `spectral_index_limit(s1, nu1, limit2, nu2)`: Limit on α when a source is not detected at `nu2`. A lower limit if `nu2 < nu1`, an upper limit if `nu2 > nu1`.
- `fit_spectra(nu, s, e, curvature=False, nu0=None)`: Weighted fits of `ln S = ln S0 + α x + β x²` with `x = ln(ν/ν0)`, for every source at once.
- `match_frequencies(cats, radius_arcsec, reference=0)`: Match catalogues at several frequencies to one of them. One row per reference source, with NaN where there is no match.
- `spectral_index_map(img1, img2, min_snr=5.0)`: Spectral index and error maps from two images. They must already share the pixel grid; they are convolved to a common beam.
- `write_catalog(t, path, overwrite=True)`: Write ECSV, FITS or VOTable, chosen by the file name. ECSV keeps all metadata.
- `read_catalog(path, validate=True)`
- `write_regions(t, path, color='cyan')`: DS9 region file with one ellipse per source. CARTA reads it as well.
- class `ResolvedResult`
- `resolved_sources(t, nsigma=3.0, bright_snr=20.0)`: Which sources are larger than the point spread function that the image really has.

### `source_finding.completeness`

Completeness, flux bias and false detections, measured by injecting artificial sources.

- class `CompletenessResult`
  - `.level(self, fraction=0.95)`: Flux density (Jy) above which every bin is at least this complete; NaN if never reached.
- `measure(img, flux_range, n_bins=10, n_per_bin=100, per_image=50, sources=None, finder=None, response=None, seed=0, match_arcsec=None, workers=None)`: Inject point sources into an image, run the finder, and count what comes back.
- `false_detections(img, finder=None)`: Detections in the negated image, as an estimate of the number of false ones. Valid when the noise is symmetric; negative bowls around bright sources add to it.

### `source_finding.gaussfit`

Island detection with elliptical Gaussian fits.

- class `FinderConfig`
- `condon_errors(peak, maj, mnr, pa, rms, beam)`: 1σ errors of a fitted Gaussian. Sizes are fitted (convolved) FWHM in arcsec; `peak` and `rms` have the same unit.
- `propagate_errors(p, e, n, rms, beam, fix_shape=False)`: 1σ errors of (peak, east, north, maj, min, pa, total) per component of an unweighted least-squares fit.
- `fit_island(z, e, n, rms, beam, max_gauss, fix_shape, ppb)`: Fit 1 to `max_gauss` Gaussians, adding one while that improves the BIC. Returns parameters, reduced χ² and convergence.
- `find_sources(img, config=None, rms=None, background=None)`: Detect and fit sources in an image in Jy/beam. Returns a table in the standard source schema.
- `model_image(cat, img, only=None)`: Image (Jy/beam) of the fitted Gaussians, to subtract from the data or to look at the residuals.

### `source_finding.pybdsf`

PyBDSF (Mohan & Rafferty 2015), the source finder behind LoTSS, returning the standard catalogue.

- class `PyBDSFConfig`: `rms_box` and `rms_box_bright` are (box, step) in pixels; by default PyBDSF chooses them.
- class `PyBDSFResult`
- `to_standard(raw, freq_hz, beam, flux_name='Source_id')`: Convert a PyBDSF catalogue. RA errors in PyBDSF are in degrees on the sky, so they are RA·cos(Dec) already.
- `run(image, out_dir, config=None, detection_image=None)`: Run PyBDSF on an image and collect its catalogues and maps.

## `achird_radio.spectral`

### `spectral.cube`

Operations on spectral cubes that may be larger than memory.

- `velocity(cube, rest_hz=U.HI_REST_HZ, convention='radio')`: Channel velocities in km/s, in the spectral frame of the file (header SPECSYS). No frame conversion is done.
- `channel_widths(x)`: Positive width of each channel of an axis that need not be evenly spaced.
- `channel_rms(cube, workers=None)`: Noise per channel, insensitive to emission that fills less than about a third of the field. NaN for blank channels.
- class `NoiseModel`: Noise of a cube as the product of a level per channel and a pattern on the sky.
  - `.at(self, channels=slice(None), rows=slice(None))`: Noise for a block of the cube, in a shape that broadcasts to (channels, rows, x).
- `noise_model(cube, smooth_beams=None, min_channels=20, max_bytes=None)`: Measure the noise of a cube.
- `noise_balance(cube, noise, channels=None)`: Noise in the outer third of the field over that in the inner third, both in units of `noise`. It is 1 when the noise model is right.
- `to_common_beam(cube, target=None, workers=None)`: Convolve all channels to one beam. Fluxes and moments of a cube whose beam changes with frequency are wrong without this.
- `contsub(cube, line_channels=None, order=1, max_bytes=None, line_mask=None, path=None)`: Fit a polynomial to the line-free channels of every spectrum and subtract it. Returns the line cube and the continuum at the band centre.
- `contsub_auto(cube, order=1, threshold=5.0, n_iter=4, sample=2000000)`: Continuum subtraction that finds the line itself. Returns the line cube, the continuum and the voxels that were left out of the fit.
- `source_mask(cube, threshold=4.0, spatial=(0.0, 1.0, 2.0), spectral=(1, 3, 7), rms=None, min_voxels=None, grow=2.5, reliability=0.0, sample=2000000)`: Mask emission by smoothing at several scales and clipping, the approach of SoFiA (Serra et al. 2015).
- class `Moments`
  - `.write(self, prefix)`
- `moments(cube, rest_hz=U.HI_REST_HZ, mask=None, rms=None, convention='radio', min_snr=3.0, noise_correlation=1.0, max_bytes=None)`: Moments 0, 1 and 2 with 1σ errors, from the channels selected by `mask`.
- `spectrum(cube, region, rms=None)`: Flux density (Jy) per channel in a 2-D or 3-D mask, and its error. The error uses the number of beams in the region.
- `injection_test(line, noise, mask, free, flux, measure, n=20, seed=0)`: Error of a flux measurement, from repeating it on copies of the emission in the cube's own noise.
- `single_dish_ratio(total, single_dish, rest_hz, velocity_range, position)`: Compare an integrated map (Jy/beam km/s) with a single-dish cube, which also sees smooth emission that an interferometer misses.
- `to_dask(path, chunks='auto')`: The cube's data as a dask array, read lazily from the file. Degenerate axes are kept.
- `to_spectral_cube(path, use_dask=True)`: Open the file with the `spectral-cube` package.

### `spectral.linefit`

Gaussian line fits for every spectrum in a cube, with the number of components chosen by the BIC.

- `gaussians(x, p)`
- `fit_spectrum(x, y, err, max_components=2, min_snr=4.0, noise_correlation=1.0, absorption=False)`: Fit 0 to `max_components` Gaussians. `x` in km/s. Returns parameters (amplitude, centre, sigma), their errors, BIC and χ².
- class `LineFitMaps`
  - `.flux(self)`: Integrated line intensity per component, in cube units times km/s.
- `fit_cube(cube, rest_hz=U.HI_REST_HZ, mask2d=None, rms=None, max_components=2, backend='processes', workers=None, batch=256, **kw)`: Fit every spectrum in `mask2d`. `backend="mpi"` spreads the work over MPI ranks.

### `spectral.physical`

Masses and column densities from line fluxes.

- `hi_mass(flux_jy_hz, d_l_mpc)`: HI mass in solar masses from `∫S dν` (Jy Hz, observed frame) and the luminosity distance: 49.7 D_L² S, for optically thin gas.
- `hi_mass_velocity(flux_jy_kms, d_l_mpc, z=0.0)`: HI mass from `∫S dv` in Jy km/s with `dv = c dν/ν_rest × (1+z)²`, i.e. optical-velocity widths c·Δz: `2.36e5 D_L² S / (1+z)²`.
- `hi_column_density(m0_jybeam_kms, beam, z=0.0)`: Column density (cm⁻²) from a moment-0 map in Jy/beam km/s: `1.10e24 (1+z)² S/(θmaj θmin)` with widths c·Δz. Optically thin gas.
- `line_luminosity(flux_jy_kms, nu_obs_ghz, d_l_mpc, z)`: L' in K km/s pc²: `3.25e7 S Δv ν_obs⁻² D_L² (1+z)⁻³` (Solomon & Vanden Bout 2005), used for CO.
- `molecular_mass(l_co_prime, alpha_co=4.3, r_j1=1.0)`: Molecular gas mass. `alpha_co` in M☉/(K km/s pc²): 4.3 for the Milky Way including helium, about 0.8 in starbursts. This factor dominates the error.
- `line_width(v, s, level=0.5)`: Width (km/s) at a fraction of the peak and the central velocity, by linear interpolation from the outside inwards.

### `spectral.pv`

Position-velocity slices.

- class `PVSlice`
  - `.write(self, path)`
- `path_from_center(center, pa_deg, length_arcsec)`: End points of a slice through a position. Offsets grow in the direction of the position angle.
- `pv_slice(cube, path, width_arcsec=0.0, rest_hz=U.HI_REST_HZ, step_arcsec=None)`: Slice along a path of two or more positions, averaged over `width_arcsec` across it. Bilinear interpolation; blank pixels are left out of the average.

### `spectral.stacking`

Stacking of spectra and images to detect a population below the noise of a single source.

- class `Stack`
- `stack_spectra(velocity, flux, rms, v_sys, half_width=1000.0, dv=None, weights=None, n_boot=500, seed=0)`: Weighted mean of spectra after shifting each by its systemic velocity (km/s).
- `stack_images(img, ra, dec, half_size=15, method='median', rms=None, n_boot=200, seed=0)`: Stack cutouts at given positions, with bootstrap errors and a control stack at positions shifted by a few cutout widths.

## `achird_radio.polarimetry`

### `polarimetry.leakage`

On-axis and residual polarisation leakage, and corrections of Q and U.

- class `Leakage`: Fractional leakage of Stokes I into Q and U, per channel.
  - `.fraction(self)`
  - `.smooth(self, freq_hz, order=2)`: Polynomial in frequency through the leakage per channel.
- `measure(i, q, u, sigma, min_sources=5)`: Leakage from sources that should be unpolarised. Arrays have shape (source, channel); `sigma` is the noise per channel in Q and U.
- `correct(i, q, u, leak, axis=0)`: Subtract `leakage × I` from Q and U. `axis` is the channel axis.
- `derotate(q, u, freq_hz, rm, axis=0)`: Remove a known Faraday rotation, for example the ionospheric one from :func:`achird_radio.calibration.ionosphere.ionospheric_rm`.
- `leakage_window(rm_ionosphere, fwhm)`: Faraday depths where instrumental leakage ends up. Leakage is constant in the frame of the telescope, so after an ionospheric correction it moves from 0 to minus the ionospheric RM.

### `polarimetry.qufit`

Direct fits of Q(λ²) and U(λ²), with the model chosen by the BIC.

- `model(params, lam2, kind)`: Complex polarisation. Parameters per component: Re and Im of P at λ²=0, RM, and σ_RM for `external` (Burn's external dispersion, `exp(−2σ²λ⁴)`).
- class `QUFit`
  - `.rm(self)`
  - `.e_rm(self)`
  - `.polarised(self)`
- `fit(q, u, sigma, freq_hz, kinds=('screen', 'external'), max_components=2)`: Fit all models and return them with the best (lowest BIC) first. Start values come from RM synthesis with RM-CLEAN.

### `polarimetry.rmsynth`

RM synthesis (Burn 1966; Brentjens & de Bruyn 2005) and RM-CLEAN (Heald 2009).

- class `RMSetup`: What a set of channels can measure. All values in rad m⁻².
  - `.lam2_std(self)`
  - `.describe(self)`
- `setup(freq_hz, weights=None, channel_width_hz=None)`
- `phi_axis(s, phi_max=None, oversample=5.0)`: Faraday depths symmetric around zero, with `oversample` samples per resolution element.
- `rmsf(s, phi)`: RM spread function on twice the range of `phi` (2n−1 samples), as RM-CLEAN needs it.
- `synthesize(q, u, s, phi, backend='numpy')`: Faraday spectra. `q` and `u` have shape (channel, ...); the result has shape (φ, ...) in the same unit per RMSF beam.
- class `CleanResult`
- `clean(fdf, s, phi, threshold, gain=0.1, max_iter=1000)`: RM-CLEAN down to `threshold` (absolute, for example 5 times the noise in Q or U divided by the square root of the number of channels).
- class `PeakMaps`
- `debias(p, sigma)`: Remove the positive bias of a peak in a Faraday spectrum: `sqrt(P² − 2.3σ²)` (George, Stil & Keller 2012). Zero below that. Not reliable under about 8σ.
- `peaks(fdf, s, phi, sigma, min_snr=8.0)`: Properties of the strongest peak in each spectrum, with a Gaussian through the three highest samples.
- `fdf_noise(sigma_chan, weights)`: Noise in the real or imaginary part of the Faraday spectrum from the noise per channel in Q and U.
- `synthesize_cubes(q, u, prefix, *, phi=None, phi_max=None, weights='variance', clean_sigma=5.0, min_snr=8.0, save_fdf=False, max_bytes=None, backend='numpy')`: RM synthesis of Stokes Q and U cubes, in blocks of rows, with maps of the peak written as FITS files.

## `achird_radio.time_domain`

### `time_domain.filterbank`

Search-mode data: SIGPROC filterbank files and PSRFITS, including the 1-bit files of the Apertif time-domain releases.

- class `Filterbank`: Total intensity as (channel, time). `freq` holds channel centres in MHz, in the order of the data.
  - `.synthetic(self)`
  - `.channel_width(self)`
- `unpack(raw, nbits, big_endian_bits=False)`: Unpack 1, 2 or 4-bit samples. SIGPROC stores the first sample in the lowest bits; PSRFITS in the highest (`big_endian_bits`).
- `read_sigproc(path, start=0, count=None)`: Read `count` samples from sample `start`; only that part of the file is read.
- `write_sigproc(path, fb, nbits=8)`: Write an 8 or 32-bit file. Data for 8 bits must already lie in 0-255.
- `read_psrfits(path, first_subint=0, n_subint=None)`: Read search-mode PSRFITS (1, 2, 4 or 8 bits) and apply the stored scales, offsets and weights.

### `time_domain.imageseries`

Variability and transients in a series of radio images of one field.

- class `LightCurves`
  - `.to_achird(self, i)`: One light curve as a data frame for :mod:`achird.time_domain`.
- `build(images, mjd, ra, dec, rms=None)`: Measure every position in every image, detected or not, so that light curves have no gaps where a source fades below the detection limit.
- `align_flux_scale(lc, min_snr=20.0, min_sources=5, n_iter=5)`: Remove per-epoch flux-scale differences with the median ratio of bright sources to their own average.
- `variability(lc)`: Variability measures per source.
- `select_variables(t, false_discovery_rate=0.05, min_v=0.1)`: Sources that vary, with the false discovery rate controlled over the whole sample (Benjamini & Hochberg 1995).
- `find_transients(images, mjd, reference, threshold=6.0, match_arcsec=None, finder_config=None)`: Sources in single epochs that are missing from a deeper reference catalogue, with their light curve summarised.
- `structure_function(lc, i, n_bins=8)`: First-order structure function of the fractional flux of one source, with the noise term removed. The pairs share epochs, so the bins are correlated.
- `surface_density(n_detected, area_deg2, n_epochs, confidence=0.95)`: Transient surface density per epoch (deg⁻²): estimate, lower and upper limit from exact Poisson statistics (Gehrels 1986).

### `time_domain.singlepulse`

Search for single dispersed pulses: pulsars and fast radio bursts.

- `dispersion_delay(dm, freq_mhz, ref_mhz=np.inf)`: Delay in seconds relative to `ref_mhz`: `t = DM / 2.41e-4 × (ν⁻² − ν_ref⁻²)`.
- `smearing(dm, freq_mhz, width_mhz)`: Dispersion within one channel, in seconds.
- `dm_plan(fb, dm_max, dm_min=0.0, tolerance=1.25)`: Trial DMs. Between neighbouring trials the pulse broadens by at most `tolerance`, for a pulse as narrow as the sampling and channel smearing allow (Levin 2012).
- class `SearchConfig`
- `clean(fb, cfg)`: Normalise channels to zero mean and unit variance, mask outlying ones, and remove the zero-DM signal. Returns data and the mask of good channels.
- `search(fb, dms, config=None)`: Find pulses above `threshold` σ. Returns one row per cluster of detections, at the trial with the highest S/N.
- `inject_pulse(fb, dm, time_s, width_s, snr, spectral_index=0.0)`: Add a Gaussian pulse (FWHM `width_s`) whose S/N after ideal dedispersion and matched filtering is `snr`, given the noise of the data. Channel smearing is included.
- `simulate(n_chan=384, n_time=16384, tsamp=0.002048, f_low=1220.0, f_high=1520.0, seed=0)`: Gaussian noise with the layout of an Apertif time-domain file (384 channels, 2.048 ms). SYNTHETIC.
- `dedispersed(fb, dm, ref_mhz=None)`: Dynamic spectrum (channel, time) with the dispersion of `dm` removed, for plots. Samples shifted in from outside are NaN.

## `achird_radio.multiwavelength`

### `multiwavelength.astrometry`

Astrometric offsets between two catalogues.

- class `Offset`
- `offset(a, b, radius_arcsec, n_boot=500, seed=0)`: Median offset of `b` relative to `a` with bootstrap errors. Use compact, isolated sources; extended ones have physical offsets.
- `apply(t, o)`: Shift the first catalogue onto the frame of the second one.

### `multiwavelength.crossid`

Identify radio sources with optical or infrared counterparts by the likelihood ratio (Sutherland & Saunders 1992), as done for LoTSS.

- class `LRResult`
- `estimate_q0(sep_nearest, sep_random, sigma, radii)`: Fraction with a counterpart from the number of blank fields as a function of radius (Fleuren et al. 2012). This is not biased by clustering or by sources with two candidates.
- `identify(radio, optical, mag, *, sigma_extra_arcsec=0.3, radius_arcsec=None, bins=None, seed=0)`: Likelihood-ratio identification of the sources in `radio` (needs ra, dec, e_ra, e_dec) in `optical` (needs ra, dec and a magnitude column).
- `co_match(a, b)`

### `multiwavelength.forced`

Photometry at given positions, with upper limits for non-detections.

- `forced_peak(img, ra, dec, rms=None)`: Brightness (Jy/beam) and noise at positions in a radio image, by cubic interpolation. For an unresolved source this is its flux density.
- `aperture(data, wcs, ra, dec, radius_arcsec, annulus_arcsec=None, error=None, aperture_correction=1.0)`: Aperture photometry in an optical, infrared or X-ray image, in the units of the data times pixels.
- `detections_and_limits(flux, err, detect_sigma=3.0, limit_sigma=3.0)`: Split measurements into detections and upper limits. The limit is `max(flux, 0) + limit_sigma × err`. For fits use the fluxes and errors themselves: they hold more information than a limit.

### `multiwavelength.sed`

Radio to infrared spectral energy distributions: models, fits with upper limits, luminosities and the infrared-radio correlation.

- `power_law(nu, log_s0, alpha, nu0=1400000000.0)`
- `curved_power_law(nu, log_s0, alpha, q, nu0=1400000000.0)`: `S = S0 (ν/ν0)^α exp(q ln²(ν/ν0))`; q < 0 for a spectrum that turns over.
- `thermal_nonthermal(nu, log_s0, alpha, f_th, nu0=1400000000.0)`: Synchrotron plus optically thin free-free emission (α = −0.1), with `f_th` the thermal fraction at ν0.
- `absorbed_power_law(nu, log_s0, alpha, log_nu_t, nu0=1400000000.0)`: Synchrotron behind a free-free absorbing screen with optical depth 1 at ν_t: `S0 (ν/ν0)^α exp(−(ν/ν_t)^−2.1)`.
- `modified_blackbody(nu, log_s0, temp, beta, z=0.0, nu0=350000000000.0)`: Optically thin dust, normalised at the observed frequency ν0. `temp` is the rest-frame dust temperature in K; the CMB is not included.
- class `SEDFit`
  - `.log_likelihood(self, theta, nu, s, e, limit)`
- `fit(model, nu, s, e, limit=None, bounds=None, **fixed)`: Maximum-likelihood fit in linear flux, so that faint and negative measurements enter correctly.
- `radio_luminosity(s_jy, freq_obs, freq_rest, alpha, z, cosmology=None)`: Rest-frame monochromatic luminosity in W/Hz: `4π D_L² S (1+z)^−(1+α)`, scaled from the observed to the wanted rest frequency with `alpha`.
- `infrared_luminosity(fit_, z, lam_um=(8.0, 1000.0), cosmology=None)`: Luminosity (L☉) of a fitted dust model between two rest-frame wavelengths. A single modified blackbody lacks the warm dust below about 50 µm, so it underestimates L(8-1000 µm).
- `q_ir(l_ir_lsun, l_radio_w_hz)`: `q = log10(L_IR / 3.75e12 Hz) − log10(L_1.4GHz)` with L_IR in W; about 2.6 for star-forming galaxies, with a scatter of 0.2-0.3 dex. Much lower values indicate an AGN.

## `achird_radio.statistics`

### `statistics.bayes`

Bayesian parameter estimation with emcee, with explicit priors and convergence checks.

- class `Uniform`
  - `.logp(self, x)`
  - `.draw(self, r, n)`
- class `Normal`
  - `.logp(self, x)`
  - `.draw(self, r, n)`
- class `Posterior`
  - `.summary(self, confidence=0.68)`
- `sample(log_likelihood, priors, start=None, n_walkers=None, max_steps=50000, check_every=1000, seed=0, require_convergence=True)`: Sample a posterior until the chain is at least 50 autocorrelation times long and that time is stable to 5 %.
- `fit_line(x, y, ex=0.0, ey=0.0, upper_limit=None, **kw)`: Straight line `y = a (x − x̄) + b` with Gaussian intrinsic scatter, errors in both coordinates and upper limits in y.

### `statistics.ml`

Classification with the checks that make its probabilities usable.

- class `Validation`: Scores from grouped cross-validation. `skill` compares the Brier score with always predicting the class frequencies: 0 is useless, 1 perfect.
- class `TrainedClassifier`
  - `.predict(self, x, min_probability=0.0)`: Class, probability, and whether the object resembles the training set. Objects that do not, or with a lower probability than asked, get the class `"unknown"`.
- `train(x, y, groups, features, n_splits=5, domain_quantile=0.99, seed=0, n_trees=300)`: Train a calibrated random forest and validate it on unseen groups.

### `statistics.populations`

Source counts, luminosity functions and samples with upper limits.

- `poisson_interval(n, confidence=0.6827)`: Exact central Poisson interval for counts (Garwood 1936; the values tabulated by Gehrels 1986).
- `visibility_area(rms, pixel_area_arcsec2, threshold_sigma=5.0)`: Area (deg²) over which a point source of a given flux density (same unit as `rms`) exceeds the detection threshold.
- `source_counts(flux_jy, area, bins, completeness=None, min_completeness=0.5)`: Euclidean-normalised differential counts `S^2.5 dN/dS` in Jy^1.5 sr⁻¹, with Poisson errors.
- `luminosity_function(lum, z, flux_limit_jy, freq_obs, freq_rest, alpha, area_deg2, z_range, bins_log10, cosmology=None, completeness=None)`: Luminosity function per dex (Mpc⁻³ dex⁻¹) with the 1/Vmax method (Schmidt 1968) for a radio flux limit.
- `kaplan_meier(value, upper_limit)`: Cumulative distribution `P(X ≤ x)` of a sample with upper limits (Feigelson & Nelson 1985), with Greenwood errors.
- `km_median(t)`: Median of a Kaplan-Meier estimate; NaN when more than half of the sample lies below the lowest detection.

### `statistics.resample`

Bootstrap intervals, permutation tests and multiple-testing control.

- `bootstrap(data, statistic, n=2000, confidence=0.95, seed=0)`: Statistic with its standard error and percentile interval. Resamples rows, so pass related columns together. Unreliable for extremes and for fewer than about 20 rows.
- `permutation_test(a, b, statistic=None, n=9999, seed=0)`: Two-sided p-value that two samples come from the same distribution. Never returns 0: the smallest value is 1/(n+1).
- `benjamini_hochberg(p, rate=0.05)`: Which tests to accept so that the expected fraction of false ones is at most `rate` (Benjamini & Hochberg 1995). NaN is never accepted.

## `achird_radio.visualisation`

### `visualisation.plots`

Static figures for papers and reports.

- `style()`: Settings for all figures of the toolbox, for use in a `with` block.
- `image(img, *, title='', contours=None, levels=None, vmin=None, vmax=None, stretch='asinh', diverging=False, center_value=0.0, scale_bar_arcsec=None, markers=None, label=None, figsize=(5.4, 4.6))`: Image with sky coordinates, beam, colour bar and optional contours from another image (reprojected by matplotlib through its WCS).
- `spectrum(x, y, err=None, models=None, xlabel='Velocity (km/s)', ylabel='Flux density (Jy)', title='', synthetic=False)`: Spectrum as a step line with its 1σ band, and models as smooth lines.
- `pv(s, title='')`: Position-velocity slice.
- `faraday(phi, spectra, threshold=None, unit='Jy/beam/RMSF', title='', synthetic=False)`: Amplitude of one or more Faraday spectra.
- `light_curves(mjd, curves, ylabel='Flux density (Jy/beam)', title='', synthetic=False)`: Up to four light curves with 1σ errors, one panel each on a shared time axis, because their fluxes usually differ too much for one panel.
- `sed(nu, s, e, limit=None, fits=None, title='', synthetic=False)`: Spectral energy distribution with fitted models. Upper limits are drawn as arrows.
- `comparison(x, y, ex=None, ey=None, xlabel='', ylabel='', title='', log=True, synthetic=False)`: Two measurements of the same quantity against each other, with the line of equality.
- `source_counts(tables, title='', synthetic=False)`: Euclidean-normalised counts from :func:`achird_radio.statistics.populations.source_counts`.
- `completeness(bins, title='', synthetic=False)`: Completeness against flux density with 95 % intervals.
- `pulse(fb, dm, time_s, window_s=0.2, title='')`: Dedispersed pulse: summed profile above the dynamic spectrum, which is averaged to about 64 channels and at most 200 time bins.
- `save(fig, path, formats=('png', 'pdf'), dpi=200)`: Save in several formats next to each other and close the figure.

### `visualisation.viewers`

Hooks to interactive viewers. CARTA is the best choice for large cubes; DS9 and Aladin suit quick looks.

- `carta_command(image, port=3002, container=None, browser=True)`: Command that starts CARTA with an image. Uses the installed program, or the `cartavis/carta` container when that is missing. The server listens on this machine only.
- `carta_url(image, token, port=3002)`: Address of a running CARTA server that opens an image. CARTA prints the token when it starts.
- `ds9_command(images, regions=None, scale='zscale')`
- `launch(command)`: Start a viewer in the background.
- `samp_send(path, name='')`: Send an image or table to every program connected through SAMP (DS9, Aladin, TOPCAT). Returns the number of programs reached.

## `achird_radio.workflows`

### `workflows.candidates`

Put the finds of a workflow run in ACHIRD's candidate database, next to those from other telescopes.

- `collect(work)`: What a finished run selected as unusual. Empty for a workflow that does not search for such things.
- `register(work, db=None, everything=False)`: Add the finds of a run to the database: by default the one that all ACHIRD tools share, and for simulated data one in the folder of the run. Returns `(ID, True if new)` for each, and the database.

### `workflows.common`

Shared parts of the workflows: configuration, run records, the report, and starting Snakemake.

- `available()`: Name and first configuration comment of every workflow.
- `default_config(name)`
- `merge(base, new, where='')`: Update a configuration. A key that the defaults do not have is an error, so a typing mistake cannot pass unnoticed.
- `assignments(items)`: Turn `["imaging.niter=5000", "mode=live"]` into a nested dictionary. Values are read as YAML.
- `prepare(name, workdir, config=None, settings=None)`: Write the complete configuration of a run to `workdir/config.yaml` and return its path. A configuration that is already there is the starting point.
- `run(name, workdir, config=None, settings=None, cores=None, dry_run=False, extra=None)`: Run a workflow, or continue one that stopped. Steps that are complete are skipped. Returns the path of the report.
- class `Check`: One number with the range in which it is acceptable. `value` is None when the check could not run; `note` then gives the reason.
  - `.ran(self)`
  - `.passed(self)`
  - `.to_dict(self)`
- class `Report`: Collects results and writes `summary.json` and `report.md`.
  - `.add(self, name, text, **data)`
  - `.check(self, name, value, low, high, note='')`
  - `.not_run(self, name, reason)`: Record a check that these data do not allow. The report is then incomplete, never passed.
  - `.status(self)`: `failed` when a check failed, `incomplete` when one could not run or there are none, otherwise `passed`.
  - `.write(self, work)`
- `read_json(path)`
- `write_json(path, data)`
