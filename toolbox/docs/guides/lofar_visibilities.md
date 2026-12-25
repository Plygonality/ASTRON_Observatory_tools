# How to analyse LOFAR visibilities from the archive

Goal: an image and a source catalogue from raw LOFAR HBA data.

## Before you start

- **Account.** All staging needs a LOFAR account with LTA user rights, also for public data. Proprietary data also need membership of the project.
- **Size.** An 8-hour HBA observation can be several terabytes. Start with a few subbands.
- **Which calibration do you need?** This workflow solves for one set of gains per station (direction-independent). That suits bright sources near the centre, tests and low resolution. For 6″ images at LoTSS depth use LINC followed by ddf-pipeline or Rapthor, and for sub-arcsecond images the LOFAR-VLBI pipeline. If the LoTSS image of your field is good enough, start from that instead: [LoTSS guide](lotss.md).

## 1. Choose and stage the files

Search the [LTA](https://lta.lofar.eu) for the target and its flux calibrator, and save the SURLs, one per line, in `target.txt` and `calibrator.txt`.

```bash
export STAGEIT_API_TOKEN=...          # from your StageIT profile page
achird-radio stage target.txt --wait
```

Tape takes hours to days. The workflow can also do this step: it saves the request number and continues with the same request when you start it again.

## 2. Configure

```bash
achird-radio workflow init lofar_lta_continuum -w runs/field -s mode=live \
  -s data.target_surls=target.txt -s data.calibrator_surls=calibrator.txt
```

Settings to check in `runs/field/config.yaml`:

| Setting | Advice |
|---|---|
| `preprocess.engine` | `builtin` reads archive data, including Dysco compression. `dp3` is faster for many subbands, and is needed when bright sources such as Cas A must be removed first (demixing) |
| `preprocess.time_average`, `chan_average` | The report shows the loss at the edge from averaging. Keep it below a few percent |
| `calibration.flux_scale` | `SH12` below 300 MHz |
| `imaging.primary_beam` | `true` for real LOFAR data |
| `imaging.scale_arcsec`, `size` | At least 3 pixels per beam; the image must cover the bright sources |

If you already have Measurement Sets, set `data.target_ms` and leave the SURLs empty.

## 3. Run

```bash
achird-radio workflow run lofar_lta_continuum -w runs/field -j 16
```

When staging is complete, the LTA sends a list of download links and a macaroon (a temporary key). Save both, set `data.webdav_list` and `data.macaroon_file`, and run the command again.

## 4. Judge the result

- **Flux ratio to LoTSS** far from 1: wrong calibrator model, or strong flagging of the calibrator.
- **Position offset** above a tenth of the beam: phases were tied to a poor starting model.
- **Self-calibration** must raise the dynamic range. The workflow keeps the best cycle, not the last.
- **Artefacts around bright sources** away from the centre are the ionosphere and the station beam. This method cannot remove them.
- **Flagged fraction** above 40 %: look at the data with `achird_radio.calibration.flagging` or AOFlagger's `rfigui`.
