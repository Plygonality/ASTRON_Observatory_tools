# Shared by all workflows. Every step runs in its own Python process, with only the parts of the configuration that it uses. Changing a setting therefore repeats only the steps that depend on it.
import base64
import json
import sys
from pathlib import Path


configfile: str(Path(workflow.basedir) / "config.yaml")


STEP = f'"{Path(sys.executable).as_posix()}" -m achird_radio.workflows.step {Path(workflow.basedir).name}'


# Base64, because the Windows shell has no reliable way to quote characters such as < and " in a setting. Each step's log starts with the readable text.
def sections(*names):
    text = json.dumps({k: config[k] for k in ("mode", "seed", *names)}, sort_keys=True)
    return base64.urlsafe_b64encode(text.encode()).decode()
