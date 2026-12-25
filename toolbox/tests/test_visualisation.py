"""The figures must be made without errors, carry the synthetic label, and leave nothing open. Looks were checked by eye."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.table import Table

from achird_radio.core.errors import ExternalToolError, InvalidDataError
from achird_radio.multiwavelength import sed
from achird_radio.source_finding.gaussfit import model_image
from achird_radio.spectral import cube as C
from achird_radio.spectral import pv
from achird_radio.statistics.populations import source_counts
from achird_radio.time_domain import singlepulse as S
from achird_radio.visualisation import plots, viewers
from test_source_finding import noise_image, table
from test_spectral import cube


def figures():
    r = np.random.default_rng(0)
    img = noise_image(n=256)
    ra, dec = img.wcs.pixel_to_world_values(r.uniform(20, 236, 15), r.uniform(20, 236, 15))
    img.data = img.data + model_image(table(ra, dec, np.geomspace(5e-3, 0.3, 15)), img)
    yield "image", plots.image(img, title="Continuum", contours=img, scale_bar_arcsec=120, markers=Table({"ra": ra[-3:], "dec": dec[-3:]}))
    y, x = np.mgrid[:256, :256]
    v = img.replace(data=np.where(np.hypot(x - 128, y - 128) < 90, (x - 128) * 1.5, np.nan), unit="km/s")
    yield "velocity", plots.image(v, title="Velocity field", diverging=True, label="Velocity (km/s)")
    c = cube()
    vel = C.velocity(c)
    line = 0.02 * np.exp(-0.5 * ((vel - 10) / 25) ** 2)
    yield "spectrum", plots.spectrum(vel, line + c.data[:, 40, 40], np.full(60, 1e-3), {"Fit": line}, title="HI line", synthetic=True)
    yy, xx = np.mgrid[:96, :96]
    c.data = c.data + 0.02 * np.exp(-0.5 * ((vel[:, None, None] + 0.5 * (xx - 48) * 6) / 10) ** 2) * np.exp(-0.5 * ((yy - 48) / 6) ** 2 - 0.5 * ((xx - 48) / 15) ** 2)
    yield "pv", plots.pv(pv.pv_slice(c, pv.path_from_center(SkyCoord(150, 60, unit="deg"), 90, 400), 30), title="Major axis")
    phi = np.linspace(-50, 50, 500)
    yield "faraday", plots.faraday(phi, {"Dirty": np.sinc((phi - 10) / 4), "Cleaned": np.exp(-0.5 * ((phi - 10) / 2) ** 2)}, 0.15, title="Faraday spectrum", synthetic=True)
    t = 60000 + np.arange(16) * 7.0
    yield "light_curves", plots.light_curves(t, {n: (a * (1 + b * np.sin(t / 9)) + 0.003 * r.normal(size=16), np.full(16, 0.003)) for n, a, b in (("Source A", 0.1, 0.3), ("Source B", 0.05, 0.0))}, synthetic=True)
    nu = np.array([54, 144, 400, 1400, 3000]) * 1e6
    s = sed.absorbed_power_law(nu, -2, -0.8, 7.9)
    fits_ = {n: sed.fit(m, nu[:4], s[:4], 0.05 * s[:4]) for n, m in (("Power law", "power_law"), ("Free-free absorbed", "absorbed_power_law"))}
    yield "sed", plots.sed(nu, s, 0.05 * s, np.array([0, 0, 0, 0, 1], bool), fits_, title="Radio spectrum", synthetic=True)
    a = np.geomspace(1e-3, 1, 60)
    yield "comparison", plots.comparison(a, a * (1 + 0.1 * r.normal(size=60)), 0.03 * a, 0.05 * a, "Catalogue (Jy)", "This image (Jy)", "Flux scale", synthetic=True)
    f = 1e-3 * (1 - r.random(3000)) ** (-1 / 1.5)
    yield "counts", plots.source_counts({"Field": source_counts(f, 5.0, np.geomspace(1e-3, 0.3, 10))}, "Source counts", synthetic=True)
    b = Table({"flux": np.geomspace(2e-3, 2e-2, 8), "completeness": 1 / (1 + np.exp(-np.linspace(-4, 6, 8)))})
    b["ci_lo"], b["ci_hi"] = np.clip(b["completeness"] - 0.07, 0, 1), np.clip(b["completeness"] + 0.07, 0, 1)
    yield "completeness", plots.completeness(b, "Completeness", synthetic=True)
    fb = S.inject_pulse(S.simulate(n_time=4096), 200, 3.0, 0.008, 40)
    yield "pulse", plots.pulse(fb, 200, 3.0)


def test_all_figures(tmp_path):
    import os

    out = os.environ.get("ACHIRD_RADIO_FIGURE_DIR") or tmp_path
    n = 0
    for name, fig in figures():
        assert any("SYNTHETIC" in t.get_text() for t in fig.texts), name
        assert all(p.stat().st_size > 5000 for p in plots.save(fig, f"{out}/{name}", ("png",)))
        n += 1
    assert n == 11 and not plt.get_fignums()
    with pytest.raises(InvalidDataError, match="moment first"):
        plots.image(cube(nchan=4))


def test_viewer_commands(tmp_path, monkeypatch):
    p = noise_image(n=32).write(tmp_path / "a b.fits")
    cmd = viewers.carta_command(p, container=True)
    assert "127.0.0.1:3002:3002" in cmd and cmd[-1] == "/images/a b.fits" and any(c.endswith(":/images:ro") for c in cmd)
    assert viewers.carta_url(p, "x&y") == "http://127.0.0.1:3002/?token=x%26y&file=a%20b.fits"
    assert viewers.ds9_command([p, p], tmp_path / "r.reg")[-4:] == ["-lock", "frame", "wcs", "-tile"]
    with pytest.raises(ExternalToolError):
        viewers.launch(["no-such-viewer"])
    with pytest.raises(InvalidDataError):
        viewers.carta_command(tmp_path / "missing.fits")



def test_figures_after_the_first_are_shown_in_notebooks(tmp_path):
    """The notebook backend switches interactive mode on while it loads. If it loads inside style(), leaving style() must not undo that."""
    import os
    import subprocess
    import sys

    (tmp_path / "fake_backend.py").write_text("import matplotlib\nfrom matplotlib.backends.backend_agg import *\nmatplotlib.interactive(True)\n", encoding="utf-8")
    code = "import numpy as np; from achird_radio.visualisation import plots; import matplotlib.pyplot as plt; plots.spectrum(np.arange(9.0), np.arange(9.0)); print(plt.isinteractive())"
    env = {**os.environ, "MPLBACKEND": "module://fake_backend", "PYTHONPATH": str(tmp_path)}
    assert subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env).stdout.strip() == "True"
