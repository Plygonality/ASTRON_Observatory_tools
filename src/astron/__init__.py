"""ASTRON — Astronomical Survey and Transient Research Observatory Network.

Project owner and research lead: Emil van Dam (GitHub: Plygonality).

Quick start::

    import astron
    obs = astron.open_dataset("image.fits")          # any supported observatory
    result = astron.analyze(obs, output_dir="run1")  # detection → candidates
"""

from astron.version import __version__

__all__ = ["__version__", "open_dataset", "analyze", "list_adapters"]


def __getattr__(name):  # lazy imports keep 'import astron' fast
    if name in {"open_dataset", "list_adapters", "get_adapter"}:
        from astron.adapters import base

        return getattr(base, name)
    if name == "analyze":
        from astron.pipeline import analyze

        return analyze
    raise AttributeError(name)
