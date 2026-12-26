"""Sub tools: larger tools with commands of their own, which run as ``achird NAME ...``.

ACHIRD does not import a sub tool until someone runs it, so a tool that is not installed costs nothing. To add one,
put it in :data:`TOOLS`. Its function gets the arguments and the name to show in its help::

    def main(argv: list[str] | None = None, prog: str = "...") -> int: ...

A sub tool has the same version as ACHIRD. Tools that select something unusual write it to the candidate catalogue with :meth:`achird.candidates.CandidateStore.add`.
"""

from __future__ import annotations

import importlib
import importlib.util
import sys
from dataclasses import dataclass

from achird.version import __version__


@dataclass(frozen=True)
class Tool:
    name: str
    about: str
    module: str
    install: str
    """What to add to an ACHIRD that lacks this tool, run in the source folder."""
    needs: tuple[str, ...] = ()
    """Modules from an extra, without which the tool does not run."""

    def problem(self, needs: tuple[str, ...] = ()) -> str | None:
        """Why the tool cannot run, or None. A tool explains by itself which of its ``needs`` are missing, so only the overview asks for them."""
        how = f"In the folder with ACHIRD's source, run: {self.install} (or install it from the files of the release)"
        package = self.module.partition(".")[0]
        missing = [m for m in (package, *needs) if importlib.util.find_spec(m) is None]
        if missing:
            return f"not installed ({', '.join(missing)} missing). {how}"
        version = getattr(importlib.import_module(package), "__version__", None)
        return None if version == __version__ else f"version {version}, which does not fit ACHIRD {__version__}. {how}"


TOOLS = {
    "radio": Tool("Achird Radio", "data of radio telescopes: LOFAR, Apertif, ALMA and others",
                  "achird_radio.cli", 'pip install -e . -e "./toolbox[all]"'),
    "hunter": Tool("Achird Transient Hunter", "watch Roman's public catalogues for sources that change",
                   "achird.transient_hunter.cli", 'pip install -e ".[transient-hunter]"', ("astroquery", "pyarrow", "requests")),
}


def status() -> dict[str, str]:
    """Which sub tools are ready, and how to install the others."""
    return {name: t.problem(t.needs) or "ready" for name, t in TOOLS.items()}


def run(name: str, argv: list[str]) -> int:
    t = TOOLS[name]
    problem = t.problem()
    if problem:
        print(f"{t.name} is {problem}", file=sys.stderr)
        return 2
    return int(importlib.import_module(t.module).main(argv, prog=f"achird {name}") or 0)
