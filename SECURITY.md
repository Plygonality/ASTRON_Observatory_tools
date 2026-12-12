# Security Policy

## Reporting a vulnerability

Please use **GitHub private vulnerability reporting** ("Security" tab →
"Report a vulnerability") on this repository. Do not open a public issue for
security problems.

## What ASTRON does to stay safe

* **Credentials** are read only from environment variables (`MAST_API_TOKEN`,
  `RUBIN_RSP_TOKEN`), sent only to the archive host they belong to, never
  written to logs, sidecars, manifests or reports, and stripped from URLs
  before they are recorded. Configuration files containing keys that look
  like secrets are refused.
* **Downloads** are HTTPS-only, restricted to a list of known archive hosts
  (redirects included), resumable, size- and checksum-verified where the
  archive provides checksums, checked against the expected file format
  (an HTML login page saved as `.fits` is rejected), and stored read-only.
  Executable and script extensions are refused. **Nothing downloaded is ever
  executed.** ASTRON reads FITS and ASDF with astropy and asdf; it never
  unpickles data (`numpy.load` is used with `allow_pickle=False`).
* **Access controls are never bypassed.** HTTP 401/403 is reported to the
  user; proprietary products are skipped unless the user has their own token.
* **Data minimisation.** Catalogue queries send only coordinates and a radius.
  No image data is uploaded anywhere.
* **Raw data is immutable.** Input files are hashed before and after reading
  and opened read-only; outputs cannot be written into the input folder.
* **SQL**: the candidate database uses parameterised queries only. TAP
  queries are built from validated numbers and alphanumeric identifiers.

## Supported versions

Only the latest release receives fixes during the 0.x series.
