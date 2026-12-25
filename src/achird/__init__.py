"""ACHIRD — Archive Candidate Hunting, Inspection, Ranking and Detection.

Project owner and research lead: Emil van Dam (GitHub: Plygonality).

Quick start::

    import achird
    obs = achird.open_dataset("image.fits")          # any supported observatory
    result = achird.analyze(obs, output_dir="run1")  # detection → candidates
"""

from achird.version import __version__

__all__ = ["__version__", "open_dataset", "analyze", "list_adapters"]


def __getattr__(name):  # lazy imports keep 'import achird' fast
    if name in {"open_dataset", "list_adapters", "get_adapter"}:
        from achird.adapters import base

        return getattr(base, name)
    if name == "analyze":
        from achird.pipeline import analyze

        return analyze
    raise AttributeError(name)
