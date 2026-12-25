"""Parset builder and runner for DP3, ASTRON's streaming pre-processing and calibration pipeline.

DP3 is not on PyPI, conda-forge or in Ubuntu. Use a container that has it, such as the images published by LINC, through
``ACHIRD_RADIO_CONTAINER``. The helpers write parsets for the steps a LOFAR reduction needs; any other step can be added with
:meth:`Parset.step`. Parameter names follow the DP3 documentation, https://dp3.readthedocs.io.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from achird_radio.core.errors import InvalidDataError
from achird_radio.core.external import ToolResult, ToolRunner


def _fmt(v: Any) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (list, tuple)):
        return "[" + ",".join(_fmt(x) for x in v) + "]"
    return str(v)


@dataclass
class Parset:
    msin: str | Sequence[str]
    msout: str = "."
    in_column: str = "DATA"
    out_column: str | None = None
    steps: list[str] = field(default_factory=list)
    options: dict[str, Any] = field(default_factory=dict)

    def step(self, name: str, type_: str, **options: Any) -> Parset:
        """Append a step. Use a double underscore for a dot: ``applycal__parmdb=...``."""
        if name in self.steps:
            raise InvalidDataError(f"The step name {name!r} is used twice.")
        self.steps.append(name)
        self.options[f"{name}.type"] = type_
        self.options.update({f"{name}.{k.replace('__', '.')}": v for k, v in options.items() if v is not None})
        return self

    # Frequently used steps
    def aoflag(self, strategy: str | None = None, memory_max_gb: float | None = None) -> Parset:
        return self.step("aoflag", "aoflagger", strategy=strategy, memorymax=memory_max_gb)

    def average(self, time_step: int = 1, freq_step: int = 1, name: str = "average") -> Parset:
        return self.step(name, "averager", timestep=time_step, freqstep=freq_step)

    def flag_baselines(self, baseline: str, name: str = "flagbl") -> Parset:
        return self.step(name, "preflagger", baseline=baseline)

    def demix(self, sources: Sequence[str], skymodel: str, time_step: int, freq_step: int) -> Parset:
        """Remove bright off-axis sources (CygA, CasA, TauA, VirA) from data that still have high resolution."""
        return self.step("demix", "demixer", subtractsources=list(sources), skymodel=skymodel, timestep=time_step, freqstep=freq_step)

    def gaincal(self, parmdb: str, sourcedb: str, caltype: str = "diagonal", solint: int = 1, nchan: int = 0, name: str = "gaincal",
                use_beam: bool = True) -> Parset:
        return self.step(name, "gaincal", parmdb=parmdb, sourcedb=sourcedb, caltype=caltype, solint=solint, nchan=nchan, usebeammodel=use_beam)

    def ddecal(self, h5parm: str, sourcedb: str, mode: str = "scalarphase", solint: int = 1, nchan: int = 1, name: str = "ddecal",
               use_beam: bool = True, **options: Any) -> Parset:
        return self.step(name, "ddecal", h5parm=h5parm, sourcedb=sourcedb, mode=mode, solint=solint, nchan=nchan, usebeammodel=use_beam, **options)

    def applycal(self, parmdb: str, correction: str, name: str = "applycal") -> Parset:
        return self.step(name, "applycal", parmdb=parmdb, correction=correction)

    def applybeam(self, name: str = "applybeam") -> Parset:
        return self.step(name, "applybeam")

    def text(self) -> str:
        o: dict[str, Any] = {"msin": self.msin, "msin.datacolumn": self.in_column, "msout": self.msout}
        if self.out_column:
            o["msout.datacolumn"] = self.out_column
        if self.msout not in (".", ""):
            o["msout.storagemanager"] = "dysco"
        o["steps"] = self.steps
        return "\n".join(f"{k} = {_fmt(v)}" for k, v in {**o, **self.options}.items()) + "\n"

    def write(self, path: str | Path) -> Path:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(self.text(), encoding="utf-8")
        return path


def run_dp3(parset: Parset, parset_path: str | Path, runner: ToolRunner | None = None, log: str | Path | None = None,
            mounts: Sequence[str | Path] = ()) -> ToolResult:
    p = parset.write(parset_path).resolve()
    inputs = [parset.msin] if isinstance(parset.msin, str) else list(parset.msin)
    return (runner or ToolRunner.from_environment()).run(["DP3", str(p)], cwd=p.parent, mounts=[*inputs, *mounts], log=log)


def lofar_hba_preprocess(msin: str | Sequence[str], msout: str, time_step: int = 4, freq_step: int = 4) -> Parset:
    """Flag and average a raw LOFAR HBA observation: autocorrelations, AOFlagger, then averaging."""
    return Parset(msin, msout).flag_baselines("*&&&").aoflag().average(time_step, freq_step)
