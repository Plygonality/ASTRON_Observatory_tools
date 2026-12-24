# Shared by all workflows. Every step runs in its own Python process, with only the parts of the configuration that it uses. Changing a setting therefore repeats only the steps that depend on it.
import json
import sys
from pathlib import Path


configfile: str(Path(workflow.basedir) / "config.yaml")


STEP = f"{sys.executable} -m apdt.workflows.step {Path(workflow.basedir).name}"


def sections(*names):
    return json.dumps({k: config[k] for k in ("mode", "seed", *names)}, sort_keys=True)
