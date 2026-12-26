# FAQ

**Can ACHIRD discover new objects?** It finds and documents *candidates*. Claiming a discovery needs human investigation, independent review and usually follow-up observations; the software enforces this.

**Why is my file "UNVERIFIED"?** It was not downloaded with `achird download`, so there is no acquisition record proving its origin. Analysis works the same; only the classification ceiling is lower. Re-download with ACHIRD to get `OBSERVATION`.

**Why do most candidates look like artefacts?** By design: the ranking finds unusual measurements, and in most images the most unusual things are cosmic rays, hot pixels and saturated stars. The inspection codes help you dismiss them quickly.

**Does ACHIRD send my data anywhere?** Only when you run archive searches/downloads or online cross-matching; then it sends coordinates (not images) to the archive or catalogue service. Everything else runs locally. Achird Transient Hunter also contacts MAST, SIMBAD, VizieR and TNS on its schedule (TNS receives your TNS user ID and name) and sends alerts without coordinates to an ntfy server. It never submits to TNS.

**Do I need a token?** Only for proprietary MAST data you are entitled to (`MAST_API_TOKEN`). Public data needs none.

**Does it work with Roman data before launch?** It reads Roman L2/L3 ASDF products via `roman_datamodels` and was tested with that package's fake products; simulated Roman data are labelled SIMULATION.

**Is there a graphical interface?** Not yet. Reports are HTML/PDF; the CLI is documented step by step. A local web GUI is on the roadmap.

**Was AI used to build this?** Yes. ACHIRD was developed with AI assistance under the direction of Emil van Dam; see the development report.

**Why are Achird Radio and Achird Transient Hunter sub tools?** Radio telescopes need other methods than cameras, and watching an archive by itself is another job than analysing one image. They are separate parts, so you can leave them out, but they run as `achird radio` and `achird hunter` and put what they find in the same list.

**Where is my list of candidates?** In `.achird/candidates.db` in your home folder. `achird candidates list` shows it and names the file. Set `ACHIRD_DB` to keep it somewhere else.

**How do I cite it?** Use `CITATION.cff` and cite the catalogues and libraries used.
