"""Put the finds of a workflow run in ACHIRD's candidate database, next to those from other telescopes.

Only the time-domain workflow searches for unusual things: sources in a single epoch, sources that vary, and single pulses. The other
workflows measure and make catalogues. Select rows of those yourself with ``achird candidates add TABLE --where ... --reason ...``.
"""

from __future__ import annotations

import hashlib
import sqlite3
from pathlib import Path
from typing import Any

import numpy as np
from achird.adapters.base import classify_kind, read_acquisition_record
from achird.candidates import CandidateStore, Find, run_db
from achird.core.vocabulary import DataKind
from astropy.io import fits
from astropy.table import Table

from achird_radio.core.errors import AchirdError, InvalidDataError
from achird_radio.workflows.common import read_json

TOO_MANY = 200  # more finds than this in one run point to interference or bad images, and nothing can be deleted from the database
_PULSE_CHECKS = {"candidates in time-reversed data", "pulse candidates", "DM error", "recovered part of the S/N"}


def collect(work: str | Path) -> list[Find]:
    """What a finished run selected as unusual. Empty for a workflow that does not search for such things."""
    work = Path(work)
    if not (work / "summary.json").is_file():
        raise InvalidDataError(f"{work} has no finished workflow run (there is no summary.json).")
    if not (work / "pulses/pulses.run.json").is_file():
        return []
    summary, given = read_json(work / "summary.json"), read_json(work / "data/input.json")
    synthetic = summary["data_kind"] == "SYNTHETIC"
    sha = {Path(i["path"]).name if synthetic else i["path"]: i["sha256"] for i in read_json(work / "data/acquire.run.json")["inputs"]}
    files = [_File(p, sha[Path(p).name if synthetic else p], synthetic) for p in [*given["images"], *given["beamformed"]]]
    images, recordings = files[:len(given["images"])], files[len(given["images"]):]
    return [*_transients(work, images, summary), *_variables(work, images, summary), *_pulses(work, recordings, summary)]


def register(work: str | Path, db: str | Path | None = None, everything: bool = False) -> tuple[list[tuple[str, bool]], str]:
    """Add the finds of a run to the database: by default the one that all ACHIRD tools share, and for simulated data one in the folder of the run.
    Returns ``(ID, True if new)`` for each, and the database."""
    finds = collect(work)
    db = str(db or run_db(work, read_json(Path(work) / "summary.json")["data_kind"] == "SYNTHETIC"))
    if len(finds) > TOO_MANY and not everything:
        raise InvalidDataError(f"{len(finds)} candidates in one run are probably interference or bad images, so they were not added: nothing can be deleted from the database. "
                               f"To add them anyway: achird radio candidates {work} --all")
    if not finds:
        return [], db
    try:
        return CandidateStore(db).add(finds, "Achird Radio, workflow transient_timedomain", _run_id(work)), db
    except (sqlite3.Error, OSError) as exc:
        raise AchirdError(f"The candidates could not be written to {db}: {exc}") from exc


def _run_id(work: str | Path) -> str:
    """The same for a run that was only reported again, and different when a search ran again."""
    return "radio:transient_timedomain:" + "/".join(read_json(Path(work) / p)["finished_utc"] for p in ("images/images.run.json", "pulses/pulses.run.json"))


class _File:
    """An input file: its checksum when it was analysed, what it is, and which telescope made it."""

    def __init__(self, path: str, sha: str, synthetic: bool) -> None:
        self.name, self.sha = Path(path).name, sha
        self.kind = classify_kind(read_acquisition_record(Path(path), sha), synthetic=synthetic, observatory="radio")[0]
        self.telescope = self.instrument = self.band = ""
        self.pointing: dict[str, Any] = {}
        self.start_mjd: float | None = None
        try:
            self._header(path)
        except (OSError, KeyError, ValueError, AchirdError):
            pass  # the file has moved or lacks these fields; the candidate then goes without them

    def _header(self, path: str) -> None:
        if Path(path).suffix.lower() in (".fil", ".sigproc"):
            from achird_radio.time_domain import filterbank

            fb = filterbank.read_sigproc(path, 0, 1)
            h = fb.header
            if fb.synthetic:
                self.kind = DataKind.SYNTHETIC
            self.telescope = f"SIGPROC telescope {h['telescope_id']}" if h.get("telescope_id") else ""
            self.band, self.start_mjd = f"{(fb.freq.min() + fb.freq.max()) / 2:.0f} MHz", fb.tstart_mjd or None
            self.pointing = {k: h[k] for k in ("src_raj", "src_dej") if k in h}
            return
        h = fits.getheader(path)
        if h.get("SYNTHET") or str(h.get("SRC_NAME", "")).startswith("SYNTHETIC"):
            self.kind = DataKind.SYNTHETIC
        self.telescope, self.instrument = (str(h.get(k, "") or "").strip() for k in ("TELESCOP", "INSTRUME"))
        if "STT_IMJD" in h:  # a PSRFITS recording
            self.instrument = self.instrument or str(h.get("FRONTEND", "") or "").strip()
            self.band = f"{float(h['OBSFREQ']):.0f} MHz" if h.get("OBSFREQ") else ""
            self.start_mjd = float(h["STT_IMJD"]) + (float(h.get("STT_SMJD", 0)) + float(h.get("STT_OFFS", 0))) / 86400
            self.pointing = {k: h[k] for k in ("RA", "DEC") if k in h}
        else:
            from achird_radio.core.image import read_image

            f = np.atleast_1d(read_image(path).freq)
            self.band = f"{float(np.mean(f)) / 1e6:.0f} MHz"


def _rows(path: Path) -> list[dict[str, Any]]:
    return [dict(zip(t.colnames, r)) for t in [Table.read(path)] for r in t.filled(np.nan) if len(t)] if path.is_file() else []


def _checks(summary: dict[str, Any], pulses: bool) -> tuple[str, tuple[str, str, Any]]:
    """Flags for the checks of this search that failed, and all of them as evidence."""
    c = [x for x in summary["checks"] if (x["name"] in _PULSE_CHECKS) == pulses]
    failed, missing = [x["name"] for x in c if x["ran"] and not x["passed"]], [x["name"] for x in c if not x["ran"]]
    text = f"Checks of the workflow run: {len(c) - len(failed) - len(missing)} passed, {len(failed)} failed, {len(missing)} could not run"
    return "; ".join([*(f"failed check: {n}" for n in failed), *(f"check could not run: {n}" for n in missing)]), ("other", text, {"checks": c, "workflow_status": summary["status"]})


def _transients(work: Path, images: list[_File], summary: dict[str, Any]) -> list[Find]:
    flags, evidence = _checks(summary, False)
    out = []
    for r in _rows(work / "images/transient_candidates.ecsv"):
        f = images[int(r["epoch"])]
        out.append(Find(
            key=f"transient:{r['ra']:.4f}:{r['dec']:.4f}", source_file=f.name, source_sha256=f.sha, data_kind=f.kind, ra=r["ra"], dec=r["dec"], snr=r["snr"], observatory=f.telescope, instrument=f.instrument, filter=f.band,
            reason=f"Not in the reference catalogue, seen in {int(r['n_epochs_detected'])} of {len(images)} epochs: {r['snr']:.1f} sigma, {r['peak_flux'] * 1e3:.2f} mJy/beam at MJD {r['mjd']:.3f}",
            flags="; ".join(x for x in (flags, f"source fit flag {int(r['flag'])}" if r["flag"] else "") if x), row=r, evidence=[evidence]))
    return out


def _variables(work: Path, images: list[_File], summary: dict[str, Any]) -> list[Find]:
    rows = [r for r in _rows(work / "images/variability.ecsv") if r["variable"]]
    if not rows:
        return []
    flags, evidence = _checks(summary, False)
    curves = _rows(work / "images/light_curves.ecsv")
    kind = images[0].kind if len({f.kind for f in images}) == 1 else DataKind.UNVERIFIED
    first = images[0]
    out = []
    for r in rows:
        lc = [{k: p[k] for k in ("mjd", "flux_jy", "e_flux_jy")} for p in curves if p["source_id"] == r["source_id"]]
        out.append(Find(
            key=f"variable:{r['ra']:.4f}:{r['dec']:.4f}", source_file=f"{len(images)} images, {images[0].name} to {images[-1].name}", source_sha256=hashlib.sha256("".join(sorted(f.sha for f in images)).encode()).hexdigest(), data_kind=kind,
            ra=r["ra"], dec=r["dec"], snr=r["max_snr"], observatory=first.telescope, instrument=first.instrument, filter=first.band, flags=flags, row=r,
            reason=f"Brightness varies by {100 * r['m_debiased']:.0f} percent (modulation index) over {int(r['n_epoch'])} epochs, reduced chi-squared {r['eta']:.1f}",
            evidence=[evidence, ("time_domain", f"Light curve of {len(lc)} epochs", {"light_curve": lc})]))
    return out


def _pulses(work: Path, recordings: list[_File], summary: dict[str, Any]) -> list[Find]:
    flags, evidence = _checks(summary, True)
    out = []
    for r in _rows(work / "pulses/pulses.ecsv"):
        same = [f for f in recordings if f.name == r["file"]]
        if len(same) != 1:
            raise InvalidDataError(f"{len(same)} of the recordings are called {r['file']}, so it is not clear in which one the pulse is. Give them different names.")
        f = same[0]
        row = {**r, "pointing": f.pointing, "mjd": f.start_mjd + float(r["time_s"]) / 86400 if f.start_mjd else None}
        out.append(Find(  # without coordinates: only the pointing is known, and the beam is wide
            key=f"pulse:{r['time_s']:.3f}:{r['dm']:.1f}", source_file=f.name, source_sha256=f.sha, data_kind=f.kind, snr=r["snr"], observatory=f.telescope, instrument=f.instrument, filter=f.band, flags=flags, row=row, evidence=[evidence],
            reason=f"Short radio pulse {r['time_s']:.3f} s into the recording: {r['snr']:.1f} sigma, dispersion measure {r['dm']:.1f} pc/cm3, {r['width_s'] * 1e3:.1f} ms wide"))
    return out
