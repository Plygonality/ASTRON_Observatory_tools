import html, json, time
from urllib.parse import urlencode
from astropy.coordinates import Angle
from astropy.time import Time

CSS = """:root{color-scheme:dark}*{box-sizing:border-box}body{margin:0 auto;max-width:980px;padding:24px 16px;background:#080808;color:#e8e8e8;
font:15px/1.5 system-ui,sans-serif}h1{font-size:26px;font-weight:600;margin:0}h2{font-size:18px;margin:0}small,.m{font:11px ui-monospace,Consolas,monospace;color:#a0a0a0}
article{background:#121212;border-radius:18px;padding:18px;margin:18px 0}a{color:#fff}img,svg{width:100%;max-width:640px;height:auto;display:block;margin:12px 0}
li{margin:2px 0}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#0b0b0b;padding:12px;border-radius:10px;font-size:12px}.w{border:1px solid #777;border-radius:12px;padding:10px 14px}"""


def tns_link(c):
    return "https://www.wis-tns.org/search?" + urlencode(dict(ra=f'{c["ra"]:.6f}', decl=f'{c["dec"]:.6f}', radius=5, coords_unit="arcsec"))


def draft(cid, bands, cfg, checks):
    c = min(bands.values(), key=lambda b: next(p["mjd"] for p in b["lc"] if p["mag"] is not None))
    d = next(p for p in c["lc"] if p["mag"] is not None)
    nd = c["last_nondetection"]
    L = [f"TNS AT REPORT DRAFT for TH-{cid:04d}. Review it, then submit it yourself.", "",
         f'RA            {c["ra"]:.6f} deg   {Angle(c["ra"], "deg").to_string("hourangle", sep=":", precision=3, pad=True)}',
         f'Dec           {c["dec"]:+.6f} deg   {Angle(c["dec"], "deg").to_string("deg", sep=":", precision=2, pad=True, alwayssign=True)}',
         "AT type       PSN (check: use AGN or NUC if it sits on a galaxy nucleus)",
         f'Reporter      {cfg["tns"]["reporter"]}', f"Internal name TH-{cid:04d}",
         f'Discovery     {Time(d["mjd"], format="mjd").iso} UTC (first detection)',
         f'Photometry    {d["mag"]} +/- {d["err"]} AB, {c["filter"]}, Roman WFI, exposure {d["name"]}']
    if nd:
        L.append(f'Last non-det. {Time(nd["mjd"], format="mjd").iso} UTC, limit about {nd["limit"]} AB (estimated from the catalogue)')
    else:
        L.append("Last non-det. none: already visible in the first exposure. TNS needs archival non-detection info")
    L += ["Remarks       Found by automated comparison of public Roman WFI source catalogues. "
          "Preliminary calibration. Unclassified candidate.", "", "ALL PHOTOMETRY (MJD, filter, AB mag, error or limit, exposure)"]
    for f, b in sorted(bands.items()):
        L += [f'{p["mjd"]:.5f}  {f}  ' + (f'{p["mag"]:.3f}  {p["err"]:.3f}' if p["mag"] is not None else f'>{p["limit"]:.2f}  limit') + f'  {p["name"]}' for p in b["lc"]]
    return "\n".join(L + ["", "CHECKS"] + [f"{k}: {v}" for k, v in checks.items() if k[0] != "_"])


def curve(bands):
    pts = [(p["mjd"], p["mag"] if p["mag"] is not None else p["limit"], p["mag"] is None, f)
           for f, b in sorted(bands.items()) for p in b["lc"]]
    t0, t1 = min(p[0] for p in pts), max(p[0] for p in pts)
    m0, m1 = min(p[1] for p in pts) - .3, max(p[1] for p in pts) + .3
    X = lambda t: 60 + 500 * (t - t0) / ((t1 - t0) or 1)
    Y = lambda m: 20 + 170 * (m - m0) / (m1 - m0)
    shade = {f: s for f, s in zip(sorted(bands), ("#fff", "#aaa", "#777", "#ccc", "#999", "#666"))}
    o = ['<svg viewBox="0 0 640 230" role="img" aria-label="Light curve">']
    for m in (m0 + .3, m1 - .3):
        o.append(f'<text x="4" y="{Y(m)+4:.0f}" fill="#aaa" font-size="12">{m:.2f}</text>')
    o.append(f'<text x="60" y="222" fill="#aaa" font-size="12">MJD {t0:.1f}</text><text x="560" y="222" text-anchor="end" fill="#aaa" font-size="12">{t1:.1f}</text>')
    for t, m, lim, f in pts:
        x, y = X(t), Y(m)
        o.append(f'<path d="M{x-4:.1f} {y-3:.1f}h8l-4 7z" fill="none" stroke="{shade[f]}"/>' if lim else f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{shade[f]}"/>')
    for i, f in enumerate(sorted(bands)):
        o.append(f'<circle cx="582" cy="{26+18*i}" r="4" fill="{shade[f]}"/><text x="592" y="{30+18*i}" fill="#ccc" font-size="12">{f}</text>')
    return "".join(o) + "</svg>"


def build(store, cfg, home):
    e = html.escape
    rows = store.q("SELECT * FROM cands ORDER BY (status='new') DESC, score DESC LIMIT 100")
    st = {r["state"]: r["c"] for r in store.q("SELECT state, count(*) c FROM cats GROUP BY state")}
    err, ok = store.get("last_error"), store.get("last_ok")
    o = [f'<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta http-equiv="refresh" content="300"><title>Transient Hunter</title><style>{CSS}</style>',
         "<h1>Transient Hunter</h1>",
         f'<p class="m">LAST GOOD CYCLE {time.strftime("%Y-%m-%d %H:%M", time.localtime(ok)) if ok else "NEVER"} / {st.get("done",0)} CATALOGUES READ / {st.get("queued",0)} QUEUED / {st.get("missing",0)} UNAVAILABLE / {len(rows)} CANDIDATES</p>']
    if err:
        o.append(f'<p class="w">Last cycle failed: {e(err)}</p>')
    if not cfg["tns"]["user_id"]:
        o.append('<p class="w">TNS is not being checked. Set tns.user_id and tns.user_name in config.toml.</p>')
    if not rows:
        o.append("<p>No candidates yet. A result needs at least two epochs of the same field in the same filter.</p>")
    (home / "drafts").mkdir(exist_ok=True)
    for r in rows:
        D = json.loads(r["data"])
        B, ck = D["bands"], D.get("checks", {})
        c = max(B.values(), key=lambda b: b["score"])
        txt = draft(r["id"], B, cfg, ck)
        (home / "drafts" / f'TH-{r["id"]:04d}.txt').write_text(txt, "utf-8")
        flags = sorted({f for b in B.values() for f in b["flags"]})
        o.append(f'<article id="c{r["id"]}"><small>{e(r["status"].upper())} / SCORE {r["score"]:.1f} / {e(" ".join(sorted(B)))}</small><h2>TH-{r["id"]:04d}: {c["kind"]} by {"at least " if c["lower_limit"] else ""}{c["delta_mag"]:.2f} mag</h2>'
                 f'<p>{c["ra"]:.6f} {c["dec"]:+.6f}, {c["sigma"]:.0f} sigma'
                 + (f', extended source {c["host_arcsec"]} arcsec away' if c["host_arcsec"] is not None else "") + "</p>" + curve(B))
        if r["cutout"]:
            o.append(f'<img src="cutouts/{e(r["cutout"])}" alt="Bright and faint epoch cutouts">')
        o.append("<ul>" + "".join(f"<li>{e(k)}: {e(str(v))}</li>" for k, v in ck.items() if k[0] != "_") + "".join(f"<li>Caution: {e(f)}</li>" for f in flags) + "</ul>"
                 f'<p><a href="{e(tns_link(c))}">Live TNS check</a> (do this right before submitting)</p><details><summary>TNS report draft</summary><pre>{e(txt)}</pre></details></article>')
    tmp = home / "dashboard.tmp"
    tmp.write_text("\n".join(o), "utf-8")
    tmp.replace(home / "dashboard.html")
