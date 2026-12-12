"""A small document model rendered to Markdown, self-contained HTML and PDF.

Reports are built once as a list of blocks and rendered three ways, so the
formats cannot drift apart. HTML embeds images as base64 (one file to share,
no external requests). PDF uses matplotlib's PdfPages (no extra dependency):
text pages are typeset in a fixed-width layout, figures get their own pages.
"""

from __future__ import annotations

import base64
import html
import textwrap
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from astron.core.vocabulary import SCIENTIFIC_DISCLAIMER
from astron.version import __version__

AI_NOTE = ("ASTRON is developed by Emil van Dam with AI-assisted software development. "
           "Generated reports are computational results, not peer-reviewed findings.")


@dataclass
class Document:
    title: str
    blocks: list[tuple[str, object]] = field(default_factory=list)

    def h(self, text: str, level: int = 2):
        self.blocks.append((f"h{level}", text))
        return self

    def p(self, text: str):
        self.blocks.append(("p", text))
        return self

    def warn(self, text: str):
        self.blocks.append(("warn", text))
        return self

    def kv(self, items: dict):
        self.blocks.append(("kv", items))
        return self

    def table(self, frame: pd.DataFrame, max_rows: int = 60, floatfmt: str = "{:.4g}"):
        self.blocks.append(("table", (frame.head(max_rows), floatfmt, len(frame))))
        return self

    def image(self, path: Path, caption: str = ""):
        self.blocks.append(("img", (Path(path), caption)))
        return self

    # ---------------------------------------------------------------- render
    def _fmt(self, v, floatfmt="{:.4g}"):
        import numpy as np

        if isinstance(v, (float, np.floating)):
            return "" if pd.isna(v) else floatfmt.format(float(v))
        if isinstance(v, (list, tuple)):
            return "[" + ", ".join(self._fmt(x, floatfmt) for x in v) + "]"
        return "" if v is None else str(v)

    def markdown(self, base: Path | None = None) -> str:
        out = [f"# {self.title}", "", f"> {SCIENTIFIC_DISCLAIMER}", ""]
        for kind, val in self.blocks:
            if kind.startswith("h"):
                out += ["#" * int(kind[1]) + " " + val, ""]
            elif kind == "p":
                out += [val, ""]
            elif kind == "warn":
                out += [f"> **Note:** {val}", ""]
            elif kind == "kv":
                out += ["| Field | Value |", "|---|---|"] + [f"| {k} | {self._fmt(v)} |" for k, v in val.items()] + [""]
            elif kind == "table":
                frame, ff, n = val
                if frame.empty:
                    out += ["*(no rows)*", ""]
                    continue
                out.append("| " + " | ".join(map(str, frame.columns)) + " |")
                out.append("|" + "---|" * len(frame.columns))
                for _, r in frame.iterrows():
                    out.append("| " + " | ".join(self._fmt(v, ff).replace("|", "/") for v in r) + " |")
                if n > len(frame):
                    out.append(f"\n*{n - len(frame)} more rows in the accompanying CSV.*")
                out.append("")
            elif kind == "img":
                p, cap = val
                rel = p.relative_to(base) if base and p.is_relative_to(base) else p
                out += [f"![{cap}]({rel.as_posix()})", f"*{cap}*", ""]
        out += ["---", f"ASTRON {__version__}. {AI_NOTE}", ""]
        return "\n".join(out)

    def html(self) -> str:
        e = html.escape
        css = ("body{font-family:system-ui,Segoe UI,Arial,sans-serif;max-width:1100px;margin:2em auto;padding:0 1em;color:#212121}"
               "table{border-collapse:collapse;font-size:12px;margin:1em 0}td,th{border:1px solid #ccc;padding:3px 6px;text-align:left}"
               "th{background:#eceff1}.warn{background:#fff3e0;border-left:4px solid #ef6c00;padding:.5em 1em}"
               ".disc{background:#ffebee;border-left:4px solid #c62828;padding:.5em 1em}img{max-width:100%}"
               "figcaption{font-size:12px;color:#555}footer{margin-top:3em;font-size:11px;color:#777}")
        out = [f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>{e(self.title)}</title><style>{css}</style></head><body>",
               f"<h1>{e(self.title)}</h1>", f"<p class='disc'>{e(SCIENTIFIC_DISCLAIMER)}</p>"]
        for kind, val in self.blocks:
            if kind.startswith("h"):
                out.append(f"<{kind}>{e(val)}</{kind}>")
            elif kind == "p":
                out.append(f"<p>{e(val)}</p>")
            elif kind == "warn":
                out.append(f"<p class='warn'>{e(val)}</p>")
            elif kind == "kv":
                out.append("<table>" + "".join(f"<tr><th>{e(str(k))}</th><td>{e(self._fmt(v))}</td></tr>" for k, v in val.items()) + "</table>")
            elif kind == "table":
                frame, ff, n = val
                if frame.empty:
                    out.append("<p><em>(no rows)</em></p>")
                    continue
                head = "".join(f"<th>{e(str(c))}</th>" for c in frame.columns)
                rows = "".join("<tr>" + "".join(f"<td>{e(self._fmt(v, ff))}</td>" for v in r) + "</tr>" for _, r in frame.iterrows())
                out.append(f"<table><tr>{head}</tr>{rows}</table>")
                if n > len(frame):
                    out.append(f"<p><em>{n - len(frame)} more rows in the accompanying CSV.</em></p>")
            elif kind == "img":
                p, cap = val
                if p.exists():
                    b64 = base64.b64encode(p.read_bytes()).decode()
                    out.append(f"<figure><img src='data:image/png;base64,{b64}' alt='{e(cap)}'><figcaption>{e(cap)}</figcaption></figure>")
        out.append(f"<footer>ASTRON {__version__}. {e(AI_NOTE)}</footer></body></html>")
        return "\n".join(out)

    def pdf(self, path: Path) -> Path:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.image as mpimg
        import matplotlib.pyplot as plt
        from matplotlib.backends.backend_pdf import PdfPages

        lines: list[tuple[str, str]] = [("title", self.title)] + [("warn", ln) for ln in textwrap.wrap(SCIENTIFIC_DISCLAIMER, 100)] + [("p", "")]
        images = []
        for kind, val in self.blocks:
            if kind.startswith("h"):
                lines += [("p", ""), ("h", val)]
            elif kind in ("p", "warn"):
                for ln in textwrap.wrap(val, 100) or [""]:
                    lines.append((kind, ln))
            elif kind == "kv":
                for k, v in val.items():
                    for i, ln in enumerate(textwrap.wrap(f"{k}: {self._fmt(v)}", 100)):
                        lines.append(("mono", ln if i == 0 else "    " + ln))
            elif kind == "table":
                frame, ff, n = val
                txt = frame.to_string(index=False, max_colwidth=22, float_format=lambda v: ff.format(v))
                for ln in txt.splitlines()[:45]:
                    lines.append(("mono", ln[:120]))
                if n > min(len(frame), 44):
                    lines.append(("p", f"({n} rows in total; see CSV)"))
            elif kind == "img":
                images.append(val)
                lines.append(("p", f"[Figure: {val[1]} - see figure pages]"))
        lines.append(("p", ""))
        lines.append(("p", f"ASTRON {__version__}. {AI_NOTE}"))
        styles = {"title": dict(size=14, weight="bold", family="sans-serif"), "h": dict(size=11, weight="bold", family="sans-serif"),
                  "p": dict(size=8.5, family="sans-serif"), "warn": dict(size=8.5, family="sans-serif", color="#b71c1c"),
                  "mono": dict(size=6.8, family="monospace")}
        per_page = 62
        with PdfPages(path) as pdf:
            for start in range(0, len(lines), per_page):
                fig = plt.figure(figsize=(8.27, 11.69))
                y = 0.96
                for kind, text in lines[start:start + per_page]:
                    fig.text(0.06, y, text, va="top", **styles[kind])
                    y -= 0.0148 if kind != "title" else 0.025
                pdf.savefig(fig)
                plt.close(fig)
            for p, cap in images:
                if not Path(p).exists():
                    continue
                fig = plt.figure(figsize=(8.27, 11.69))
                ax = fig.add_axes((0.05, 0.12, 0.9, 0.8))
                ax.imshow(mpimg.imread(p))
                ax.axis("off")
                fig.text(0.05, 0.08, "\n".join(textwrap.wrap(cap, 110)), fontsize=8, va="top")
                pdf.savefig(fig)
                plt.close(fig)
            meta = pdf.infodict()
            meta["Title"] = self.title
            meta["Creator"] = f"ASTRON {__version__}"
        return path

    def write(self, base: Path, stem: str, formats=("md", "html", "pdf")) -> dict[str, Path]:
        base.mkdir(parents=True, exist_ok=True)
        out = {}
        if "md" in formats:
            out["md"] = base / f"{stem}.md"
            out["md"].write_text(self.markdown(base), encoding="utf-8")
        if "html" in formats:
            out["html"] = base / f"{stem}.html"
            out["html"].write_text(self.html(), encoding="utf-8")
        if "pdf" in formats:
            out["pdf"] = self.pdf(base / f"{stem}.pdf")
        return out
