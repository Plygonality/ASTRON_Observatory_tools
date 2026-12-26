import secrets, tomllib
from pathlib import Path

TEMPLATE = '''# transient-hunter settings
[search]
programs = [1049, 1095]   # MAST programme IDs to watch. [] = every programme (much heavier)
filters = []              # e.g. ["F062", "F158"]. [] = all imaging filters
max_catalogs_per_cycle = 120
backfill = true           # also download older exposures, which give the baseline

[detect]
epoch_gap_days = 0.5      # exposures closer than this belong to the same epoch
min_exposures = 2         # detections required inside an epoch
min_snr = 10.0
min_delta_mag = 0.3
min_sigma = 8.0
mag_floor = 0.03          # systematic error floor, mag
edge_arcsec = 2.0

[alert]
min_score = 4.0
ntfy_server = "https://ntfy.sh"
ntfy_topic = "{topic}"    # anyone who knows this name can read alerts, so they never contain coordinates
cutouts_per_cycle = 3     # look at this many candidates in the images, two of about 200 MB each. 0 = off, which lets far more false finds through

[candidates]
db = ""                   # "" = the database that all ACHIRD tools share

[tns]
user_id = 0               # number shown on your TNS account page (not a password)
user_name = ""            # your TNS user name
reporter = "Emil van Dam (independent)"
'''

DEFAULTS = tomllib.loads(TEMPLATE.replace("{topic}", ""))


def load(home):
    home = Path(home)
    cfg = {k: dict(v) for k, v in DEFAULTS.items()}
    f = home / "config.toml"
    if f.exists():
        for sec, vals in tomllib.loads(f.read_text("utf-8")).items():
            if sec not in cfg:
                raise SystemExit(f"config.toml: unknown section [{sec}]")
            for k, v in vals.items():
                if k not in cfg[sec]:
                    raise SystemExit(f"config.toml: unknown setting {sec}.{k}")
                cfg[sec][k] = v
    return cfg


def init(home):
    home = Path(home)
    home.mkdir(parents=True, exist_ok=True)
    f = home / "config.toml"
    if not f.exists():
        f.write_text(TEMPLATE.replace("{topic}", "th-" + secrets.token_urlsafe(18)), "utf-8")
    return f
