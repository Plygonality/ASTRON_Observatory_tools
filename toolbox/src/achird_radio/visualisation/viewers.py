"""Hooks to interactive viewers. CARTA is the best choice for large cubes; DS9 and Aladin suit quick looks."""

from __future__ import annotations

import shutil
import subprocess
from collections.abc import Sequence
from pathlib import Path
from urllib.parse import quote

from achird_radio.core.errors import ExternalToolError, InvalidDataError


def carta_command(image: str | Path, port: int = 3002, container: bool | None = None, browser: bool = True) -> list[str]:
    """Command that starts CARTA with an image. Uses the installed program, or the ``cartavis/carta`` container when that is missing. The server listens on this machine only."""
    p = Path(image).resolve()
    if not p.exists():
        raise InvalidDataError(f"{p} does not exist.")
    native = shutil.which("carta") is not None
    if container is None:
        container = not native
    if not container:
        return ["carta", "--host", "127.0.0.1", "--port", str(port), *([] if browser else ["--no_browser"]), "--top_level_folder", str(p.parent), str(p)]
    return ["docker", "run", "--rm", "-p", f"127.0.0.1:{port}:3002", "-v", f"{p.parent}:/images:ro", "cartavis/carta:latest", "--no_browser", "--top_level_folder", "/images", f"/images/{p.name}"]


def carta_url(image: str | Path, token: str, port: int = 3002) -> str:
    """Address of a running CARTA server that opens an image. CARTA prints the token when it starts."""
    return f"http://127.0.0.1:{port}/?token={quote(token)}&file={quote(Path(image).name)}"


def ds9_command(images: Sequence[str | Path], regions: str | Path | None = None, scale: str = "zscale") -> list[str]:
    cmd = ["ds9"]
    for i in images:
        cmd += [str(Path(i).resolve()), "-scale", scale]
    if regions:
        cmd += ["-regions", "load", "all", str(Path(regions).resolve())]
    return cmd + (["-lock", "frame", "wcs", "-tile"] if len(images) > 1 else [])


def launch(command: list[str]) -> subprocess.Popen:
    """Start a viewer in the background."""
    if shutil.which(command[0]) is None:
        raise ExternalToolError(f"{command[0]} is not installed or not on the PATH.")
    return subprocess.Popen(command)


def samp_send(path: str | Path, name: str = "") -> int:
    """Send an image or table to every program connected through SAMP (DS9, Aladin, TOPCAT). Returns the number of programs reached."""
    from astropy.samp import SAMPIntegratedClient

    p = Path(path).resolve()
    kind = "image.load.fits" if p.suffix.lower() in (".fits", ".fit") else "table.load.votable" if p.suffix.lower() in (".vot", ".xml") else None
    if kind is None:
        raise InvalidDataError("SAMP needs a FITS image or a VOTable.")
    c = SAMPIntegratedClient(name="achird-radio")
    try:
        c.connect()
    except Exception as exc:  # noqa: BLE001 - astropy raises its own SAMP errors
        raise ExternalToolError(f"No SAMP hub is running; start DS9, Aladin or TOPCAT first ({exc}).") from exc
    try:
        n = len(c.get_subscribed_clients(kind))
        c.notify_all({"samp.mtype": kind, "samp.params": {"url": p.as_uri(), "name": name or p.name}})
        return n
    finally:
        c.disconnect()
