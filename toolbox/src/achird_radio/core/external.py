"""Run external programs natively or in a container, with a full record of what was run.

The backend is chosen once, from the environment, and every tool wrapper uses it:

==========================  ==============================================================
``ACHIRD_RADIO_CONTAINER``          unset: run natively. ``docker:IMAGE`` or ``apptainer:IMAGE.sif``.
``ACHIRD_RADIO_CONTAINER_MOUNTS``   extra directories to mount, separated by ``:`` (Windows: ``;``)
==========================  ==============================================================

Commands are argument lists and never pass through a shell. In a container, each directory in ``mounts``
appears at the same path as on the host, so file arguments need no translation. Windows is the exception: there
``C:\\data`` appears as ``/c/data``, and paths in the arguments are translated.
"""

from __future__ import annotations

import logging
import os
import re
import shutil
import subprocess
import time
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path, PureWindowsPath
from typing import Any

from achird_radio.core.errors import ExternalToolError

logger = logging.getLogger(__name__)


def container_path(path: str) -> str:
    """Where a Windows folder appears in the container: ``C:\\data\\x`` becomes ``/c/data/x``."""
    p = PureWindowsPath(path)
    if not re.fullmatch("[A-Za-z]:", p.drive):
        raise ExternalToolError(f"Docker cannot use the network folder {path}. Copy the data to a local disk.")
    return "/".join(["", p.drive[0].lower(), *p.parts[1:]])


def container_argument(arg: str) -> str:
    """Translate the Windows paths within an argument, such as ``msin=C:\\data\\x.ms``."""
    return re.sub(r"(?<![A-Za-z0-9])[A-Za-z]:[\\/][^,;\"\]]*", lambda m: container_path(m[0]), arg)


@dataclass
class ToolResult:
    command: list[str]
    returncode: int
    seconds: float
    log: Path | None
    tail: str
    backend: str

    def to_dict(self) -> dict[str, Any]:
        return {"command": self.command, "returncode": self.returncode, "seconds": round(self.seconds, 3),
                "log": str(self.log) if self.log else None, "backend": self.backend}


@dataclass
class ToolRunner:
    backend: str = "native"  # "native" | "docker" | "apptainer"
    image: str | None = None
    extra_mounts: tuple[str, ...] = ()
    env: dict[str, str] = field(default_factory=dict)

    @classmethod
    def from_environment(cls) -> ToolRunner:
        spec = (os.environ.get("ACHIRD_RADIO_CONTAINER") or os.environ.get("APDT_CONTAINER", "")).strip()
        mounts = tuple(m for m in (os.environ.get("ACHIRD_RADIO_CONTAINER_MOUNTS") or os.environ.get("APDT_CONTAINER_MOUNTS", "")).split(os.pathsep) if m)
        if not spec:
            return cls()
        backend, _, image = spec.partition(":")
        if backend not in ("docker", "apptainer") or not image:
            raise ExternalToolError(f"ACHIRD_RADIO_CONTAINER={spec!r}: expected docker:IMAGE or apptainer:IMAGE.sif")
        return cls(backend, image, mounts)

    def wrap(self, command: Sequence[str], cwd: Path, mounts: Iterable[str | Path] = (), network: bool = False) -> list[str]:
        """The full command line. Without ``network`` a Docker container has no connection to the outside."""
        if self.backend == "native":
            return list(command)
        dirs = {str(cwd)}
        for m in (*mounts, *self.extra_mounts):
            p = Path(m).resolve()
            dirs.add(str(p if p.is_dir() else p.parent))
        # A directory below one that is already mounted needs no mount of its own.
        keep = sorted(d for d in dirs if not any(o != d and Path(d).is_relative_to(o) for o in dirs))
        if self.backend == "docker":
            windows = os.name == "nt"
            inside = container_path if windows else str
            # Files must belong to the user who runs this. Docker Desktop on Windows arranges that by itself.
            user = [] if windows else ["--user", f"{os.getuid()}:{os.getgid()}"]
            out = ["docker", "run", "--rm", *([] if network else ["--network", "none"]), *user, "--workdir", inside(str(cwd)), "--env", "HOME=/tmp"]
            for d in keep:
                out += ["--volume", f"{d}:{inside(d)}"]
            if windows:
                command = [container_argument(c) for c in command]
            for k, v in self.env.items():
                out += ["--env", f"{k}={v}"]
            return [*out, str(self.image), *command]
        out = ["apptainer", "exec", "--pwd", str(cwd)]
        for d in keep:
            out += ["--bind", d]
        return [*out, str(self.image), *command]

    def available(self, program: str) -> bool:
        """True when the program starts. A binary that is present but cannot load its libraries is not available."""
        if self.backend == "native" and shutil.which(program) is None:
            return False
        try:
            r = subprocess.run(self.wrap([program, "--version"], Path.cwd()), capture_output=True, encoding="utf-8", errors="replace", timeout=120,
                               check=False)
        except (OSError, subprocess.SubprocessError):
            return False
        text = r.stdout + r.stderr
        return "error while loading shared libraries" not in text and r.returncode not in (125, 126, 127)

    def version(self, program: str, pattern: str = r"(\d+(?:\.\d+)+)") -> str | None:
        try:
            r = subprocess.run(self.wrap([program, "--version"], Path.cwd()), capture_output=True, encoding="utf-8", errors="replace", timeout=120,
                               check=False)
        except (OSError, subprocess.SubprocessError):
            return None
        m = re.search(pattern, r.stdout + r.stderr)
        return m.group(1) if m else None

    def run(self, command: Sequence[str | os.PathLike], *, cwd: str | Path | None = None, mounts: Iterable[str | Path] = (),
            log: str | Path | None = None, timeout: float | None = None, check: bool = True) -> ToolResult:
        """Run a command. Its output goes to ``log``; on failure the last lines are part of the exception."""
        cmd = [os.fspath(c) if isinstance(c, os.PathLike) else str(c) for c in command]
        where = Path(cwd or Path.cwd()).resolve()
        full = self.wrap(cmd, where, mounts)
        env = {**os.environ, **self.env}
        logger.info("running: %s", " ".join(cmd))
        t0 = time.perf_counter()
        try:
            r = subprocess.run(full, cwd=where, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding="utf-8",
                               errors="replace", timeout=timeout, check=False)
        except FileNotFoundError as exc:
            raise ExternalToolError(f"{full[0]} was not found. Install it, or set ACHIRD_RADIO_CONTAINER to the toolbox image "
                                    "(see toolbox/containers).") from exc
        except subprocess.TimeoutExpired as exc:
            raise ExternalToolError(f"{cmd[0]} exceeded the time limit of {timeout} s.") from exc
        dt = time.perf_counter() - t0
        path = Path(log) if log else None
        if path:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("$ " + " ".join(cmd) + "\n" + r.stdout, encoding="utf-8")
        tail = "\n".join(r.stdout.splitlines()[-25:])
        if check and r.returncode != 0:
            raise ExternalToolError(f"{cmd[0]} failed with exit code {r.returncode}.\nCommand: {' '.join(cmd)}\n{tail}")
        return ToolResult(cmd, r.returncode, dt, path, tail, self.backend if self.backend == "native" else f"{self.backend}:{self.image}")
