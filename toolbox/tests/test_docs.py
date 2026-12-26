"""The documentation agrees with the code: generated pages, links, workflow settings and commands."""

from __future__ import annotations

import re
import shlex
import subprocess
import sys
from pathlib import Path

import pytest

from achird_radio import cli
from achird_radio.core.errors import InvalidDataError
from achird_radio.workflows import common

ROOT = Path(__file__).resolve().parents[1]
PAGES = [ROOT / "README.md", ROOT / "CHANGELOG.md", *sorted(ROOT.glob("*/**/*.md"))]
PAGES = [p for p in PAGES if "build" not in p.parts and ".venv" not in p.parts]


def test_generated_pages_are_current():
    r = subprocess.run([sys.executable, str(ROOT / "docs/generate.py"), "--check"], capture_output=True, text=True, timeout=120)
    assert r.returncode == 0, r.stdout + r.stderr


@pytest.mark.parametrize("page", PAGES, ids=lambda p: str(p.relative_to(ROOT)))
def test_links_to_files_work(page):
    links = re.findall(r"\]\((?!https?://|#|mailto:)([^)#\s]+)", page.read_text(encoding="utf-8"))
    assert not [x for x in links if not (page.parent / x).exists()]


def _commands() -> list[tuple[str, str]]:
    out = []
    for p in PAGES:
        for block in re.findall(r"```(?:bash|sh)\n(.*?)```", p.read_text(encoding="utf-8"), re.S):
            for line in block.replace("\\\n", " ").splitlines():
                if line.strip().startswith("achird radio "):
                    out.append((p.name, line.strip()))
    return out


def test_commands_in_the_documentation_are_valid():
    commands = _commands()
    assert len(commands) > 10
    bad = []
    for page, line in commands:
        try:
            a = cli.parser().parse_args(shlex.split(line, comments=True)[2:])
            if a.command == "workflow" and a.name:
                common.merge(common.default_config(a.name), common.assignments(a.set or []))  # refuses unknown settings
        except (SystemExit, InvalidDataError) as e:
            bad.append((page, line, str(e)))
    assert not bad
