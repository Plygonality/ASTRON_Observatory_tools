"""Run one step of a workflow: ``python -m achird_radio.workflows.step WORKFLOW STEP CONFIG [--threads N] ARGUMENT...``"""

from __future__ import annotations

import argparse
import base64
import importlib
import json
import logging
import os


def main(argv: list[str] | None = None) -> None:
    p = argparse.ArgumentParser(prog="python -m achird_radio.workflows.step", description=__doc__)
    p.add_argument("workflow")
    p.add_argument("step")
    p.add_argument("config", help="settings: JSON, encoded as URL-safe base64")
    p.add_argument("--threads", type=int)
    p.add_argument("paths", nargs="*")
    a = p.parse_intermixed_args(argv)
    if a.threads:  # must be set before NumPy and the kernels load
        for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
            os.environ[k] = str(a.threads)
    os.environ.setdefault("MPLBACKEND", "Agg")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    cfg = json.loads(base64.urlsafe_b64decode(a.config))
    logging.info("settings: %s", json.dumps(cfg))
    getattr(importlib.import_module(f"achird_radio.workflows.{a.workflow}.steps"), a.step)(cfg, *a.paths)


if __name__ == "__main__":
    main()
