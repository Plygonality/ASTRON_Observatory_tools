"""Self-calibration: image, predict, solve, apply, repeat, until the image stops improving.

Phase-only cycles come first and amplitudes only after that. Every cycle is compared with the best one so far, and the loop ends with
the solutions of the best cycle, not of the last one. Direction-dependent self-calibration of LOFAR data at full resolution needs
facet-based pipelines such as ddf-pipeline or Rapthor.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

import numpy as np

from achird_radio.calibration.h5parm import write_h5parm
from achird_radio.calibration.solve import Solutions, SolveConfig, apply_solutions, calibrate_ms
from achird_radio.core import ms as msio
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.external import ToolRunner
from achird_radio.core.image import read_image
from achird_radio.imaging import wsclean
from achird_radio.imaging.mosaic import robust_rms

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class Cycle:
    mode: str = "phase"
    solint_time: int = 1
    solint_chan: int = 0
    auto_mask: float = 5.0


DEFAULT_CYCLES = (Cycle("phase", 4, 0, 10.0), Cycle("phase", 1, 0, 7.0), Cycle("complex", 8, 0, 5.0), Cycle("complex", 4, 0, 5.0))


@dataclass
class SelfCalResult:
    history: list[dict[str, Any]]
    best_cycle: int  # 0 is the input calibration
    image: Path
    solutions: list[Solutions] | None  # one per Measurement Set
    products: dict[str, Path] = field(default_factory=dict)


def _quality(path: Path, residual: Path | None) -> dict[str, float]:
    im = read_image(path)
    rms = robust_rms(read_image(residual).data if residual else im.data)
    return {"rms_jy": rms, "peak_jy": float(np.nanmax(im.data)), "dynamic_range": float(np.nanmax(im.data) / rms),
            "min_over_rms": float(-np.nanmin(im.data) / rms)}


def _model_from_column(path: Path):
    """Read MODEL_DATA, which WSClean filled during imaging."""
    corr = msio.info(path).corr
    k = [i for i, c in enumerate(corr) if c in ("XX", "RR")][0]
    T = msio._tables()

    def get(b: msio.VisBlock) -> np.ndarray:
        with T.table(str(path), ack=False) as t, t.selectrows(b.rows) as s:
            return s.getcol("MODEL_DATA")[..., k][None]

    return get


def selfcal(ms: str | Path | Sequence[str | Path], out_dir: str | Path, imaging: wsclean.WSCleanConfig, cycles: Sequence[Cycle] = DEFAULT_CYCLES, *, column: str = "DATA",
            min_improvement: float = 0.0, solve: SolveConfig | None = None, reference: int = 0, runner: ToolRunner | None = None) -> SelfCalResult:
    """Run self-calibration on ``column`` and leave the best result in CORRECTED_DATA.

    Several Measurement Sets, such as frequency bands, are imaged together and solved one by one. Solutions are always derived from, and applied to, the original ``column``, so errors do not
    build up over the cycles. The loop stops when the dynamic range grows by less than ``min_improvement`` (a fraction) while the cycle type stays the same, or falls.
    """
    sets, out = [Path(m) for m in ([ms] if isinstance(ms, (str, Path)) else ms)], Path(out_dir)
    if imaging.niter <= 0:
        raise InvalidDataError("Self-calibration needs a CLEAN model: set niter.")
    base = replace(imaging, update_model=True)
    first = wsclean.image(sets, out / "cycle0", replace(base, column=column), runner)
    history = [{"cycle": 0, "mode": "input", **_quality(first.products["image"], first.products.get("residual"))}]
    best, best_i, best_sol, best_img = history[0]["dynamic_range"], 0, None, first
    for i, c in enumerate(cycles, 1):
        s = replace(solve or SolveConfig(), mode=c.mode)
        sols = []
        for m in sets:
            sol = calibrate_ms(m, _model_from_column(m), column=column, solint_time=c.solint_time, solint_chan=c.solint_chan, cfg=s).referenced(reference)
            if c.mode == "complex":  # self-calibration must not move the flux scale, so the mean gain amplitude is fixed at 1
                with np.errstate(invalid="ignore"):
                    sol.gains = sol.gains / np.exp(np.nanmean(np.log(np.abs(sol.gains))))
            apply_solutions(m, sol, column, "CORRECTED_DATA", update_flags=False)
            sols.append(sol)
        r = wsclean.image(sets, out / f"cycle{i}", replace(base, column="CORRECTED_DATA", auto_mask=max(c.auto_mask, base.auto_threshold or 0)), runner)
        q = _quality(r.products["image"], r.products.get("residual"))
        history.append({"cycle": i, "mode": c.mode, "solint_time": c.solint_time, "converged": float(np.mean([x.converged_fraction for x in sols])), **q})
        logger.info("cycle %d (%s): dynamic range %.0f, rms %.3g Jy/beam", i, c.mode, q["dynamic_range"], q["rms_jy"])
        if q["dynamic_range"] > best:
            gain = q["dynamic_range"] / best - 1
            best, best_i, best_sol, best_img = q["dynamic_range"], i, sols, r
            if gain < min_improvement and i < len(cycles) and cycles[i].mode == c.mode:
                break
        elif i < len(cycles) and cycles[i].mode == c.mode:
            break
        if q["dynamic_range"] < 0.8 * best:
            break
    for k, m in enumerate(sets):
        if best_sol is None:  # nothing beat the input: hand back the input data
            for b in msio.iter_blocks(m, column):
                msio.write_column(m, "CORRECTED_DATA", iter([(b.rows, b.vis)]))
            continue
        write_h5parm(out / ("selfcal.h5" if len(sets) == 1 else f"selfcal_{m.stem}.h5"), best_sol[k], msio.info(m).positions, overwrite=True)
        if best_i != len(history) - 1:
            apply_solutions(m, best_sol[k], column, "CORRECTED_DATA", update_flags=False)
    return SelfCalResult(history, best_i, best_img.image, best_sol, best_img.products)
