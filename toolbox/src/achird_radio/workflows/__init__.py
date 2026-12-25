"""End-to-end analyses as Snakemake workflows.

Each workflow is a folder with a ``Snakefile``, a ``config.yaml`` with every parameter and its default, and ``steps.py`` with one Python function per step. The functions work without Snakemake too. Snakemake adds
restarts, parallel steps and clusters.
"""

from achird_radio.workflows.common import available, default_config, prepare, run

__all__ = ["available", "default_config", "prepare", "run"]
