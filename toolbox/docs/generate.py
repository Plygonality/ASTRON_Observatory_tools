"""Write docs/api.md and docs/data_sources.md from the code, so that they cannot fall behind it.

Run it from the toolbox folder:  python docs/generate.py
With --check it changes nothing and fails when a file is out of date.
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "src/achird_radio"
ORDER = ("core", "data_access", "calibration", "imaging", "source_finding", "spectral", "polarimetry", "time_domain", "multiwavelength", "statistics", "visualisation", "workflows")


def _first(node: ast.AST) -> str:
    d = (ast.get_docstring(node) or "").split("\n\n")[0]
    return " ".join(d.split()).replace("``", "`").replace("|", "\\|")


def _signature(f: ast.FunctionDef) -> str:
    for a in [*f.args.args, *f.args.kwonlyargs, *f.args.posonlyargs]:
        a.annotation = None
    for a in (f.args.vararg, f.args.kwarg):
        if a:
            a.annotation = None
    return f"{f.name}({ast.unparse(f.args)})"


def api() -> str:
    out = ["# API reference", "", "Made by `docs/generate.py` from the source. Docstrings give units, assumptions and limits; read them with `help(...)`.", ""]
    for pkg in ORDER:
        out += [f"## `achird_radio.{pkg}`", ""]
        for p in sorted((SRC / pkg).glob("*.py")):
            tree = ast.parse(p.read_text(encoding="utf-8"))
            items = [n for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and not n.name.startswith("_")]
            if p.name in ("__init__.py", "step.py") or not items:
                continue
            out += [f"### `{pkg}.{p.stem}`", "", _first(tree), ""]
            for n in items:
                if isinstance(n, ast.FunctionDef):
                    out.append(f"- `{_signature(n)}`: {_first(n)}".removesuffix(": "))
                else:
                    out.append(f"- class `{n.name}`: {_first(n)}".removesuffix(": "))
                    out += [f"  - `.{_signature(m)}`: {_first(m)}".removesuffix(": ") for m in n.body if isinstance(m, ast.FunctionDef) and not m.name.startswith("_")]
            out.append("")
    return "\n".join(out).rstrip() + "\n"


def data_sources() -> str:
    from achird_radio.data_access import astron_vo, lofar_surveys, registry

    level = {"verified": "queries against the live service, December 2026", "documented": "the archive's own documentation", "client": "the astroquery package", "unconfirmed": "**not confirmed**"}
    out = ["# Data sources", "", "Made by `docs/generate.py` from `achird_radio.data_access`.", "",
           "`achird-radio archives --check` contacts every service and reports which ones answer. No service was contacted while version 0.1.0 was developed, so do this before you rely on one." if not _LIVE else _LIVE, "",
           "## Archives", "", "| Key | Archive | Contents | Access | Module | Login | Address comes from |", "|---|---|---|---|---|---|---|"]
    for a in registry.ARCHIVES.values():
        out.append(f"| `{a.key}` | [{a.name}]({a.portal}) | {a.contents} | {'TAP' if a.tap else 'Portal or own API'} | `{a.client}` | {a.auth} | {level[a.evidence]} |")
    notes = [f"- **{a.name}**: {a.note}" for a in registry.ARCHIVES.values() if a.note]
    out += ["", "### Notes", "", *notes, "", "## ASTRON VO collections", "", "Use the key with `achird-radio catalog KEY TARGET` or `astron_vo.catalog`.", "", "| Key | Survey | Frequency (MHz) | Beam (arcsec) |", "|---|---|---|---|"]
    out += [f"| `{c.key}` | {c.title} | {c.freq_mhz:g} | {c.beam_arcsec:g} |" for c in astron_vo.COLLECTIONS.values()]
    out += ["", "## LOFAR survey releases", "", "| Key | Release | Frequency (MHz) | Resolution (arcsec) | Cutouts | Reference |", "|---|---|---|---|---|---|"]
    out += [f"| `{r.key}` | [{r.title}]({r.page}) | {r.freq_mhz[0]:g} to {r.freq_mhz[1]:g} | {', '.join(f'{x:g}' for x in r.resolution_arcsec)} | {'yes' if r.cutouts else 'no'} | {r.reference} |" for r in lofar_surveys.RELEASES.values()]
    out += ["", "## Logins", "", "| Service | How |", "|---|---|",
            "| LOFAR staging | `STAGEIT_API_TOKEN`, or `api_token=...` in `~/.stagingrc` |",
            "| LOFAR download | macaroon file from the staging message |",
            "| MAST proprietary data | `MAST_API_TOKEN` |",
            "| CASDA | user name as an argument; the password is asked for and kept in the system keyring by astroquery |",
            "| ESO, ALMA proprietary data | log in with astroquery and pass the client object |",
            "", "Tokens are never written to logs, run records or file names. They are sent only to the hosts of their own archive, also after a redirect.",
            "", "## Cache", "", "Query results are kept in `~/.cache/achird-radio` (change it with `ACHIRD_RADIO_CACHE_DIR`), with the query and its date. Pass `refresh=True` to a query to ask again.",
            "", "## Downloads", "", "Downloads resume after an interruption, check sizes and checksums where the archive gives them, and refuse hosts that do not belong to the archive. Each archive has its own limit on parallel transfers."]
    return "\n".join(out) + "\n"


_LIVE = ("`achird-radio archives --check` contacts every service and reports which ones answer. In December 2026 the services marked *queries against the live service* were tested with real queries and downloads. "
         "The others were not contacted while version 0.1.0 was developed, so check them before you rely on one.")


def main() -> int:
    stale = []
    for name, text in (("api.md", api()), ("data_sources.md", data_sources())):
        p = HERE / name
        if "--check" in sys.argv:
            if not p.exists() or p.read_text(encoding="utf-8") != text:
                stale.append(name)
        else:
            p.write_text(text, encoding="utf-8")
    if stale:
        print(f"Out of date: {', '.join(stale)}. Run python docs/generate.py")
    return 1 if stale else 0


if __name__ == "__main__":
    raise SystemExit(main())
