# Archived scripts

Code from three finished work folders behind the ISMRM 2027 abstract (tag `ismrm2027-abstract`, QSM-CI v10 results), kept here so the working folders could be deleted. They are kept as they were and are not maintained; the current analysis is in `analysis/` and `scripts/`.

| Folder | What it was |
|---|---|
| `2026-10-19-findings/` | Exploratory checks on the v10 results export (variance classes, stage effects, harmonization and calibration checks, notebook builder, check renders) |
| `2026-10-27-abstract/` | Earlier working copy of the abstract figures and tables, including the Playwright scripts that captured the QSM-CI site |
| `2026-10-27-ismrm-abstract/` | Figure and table scripts of the abstract package, figure 3 design proposals, pair refits and the reference-list helper |

Changes from the originals: scanner IDs use the public `siteN-model` form, site names in the Figure 1 drafts are `Site N`, and absolute paths are environment variables:

- `EMTP_RESULTS`: the v10 results export (`pair_fits.csv`, `regional_chi_ppb.csv`, `pipeline_summary.csv`, `acquisitions.csv`).
- `EMTP_ALIGN`: per-subject registration frames from QSM-CI `scripts/repro_eval.py register` and `seg`.
- `EMTP_INPUTS`: packed QSM-CI harmonization inputs (`scripts/pack_emtp.py` in QSM-CI).
- `EMTP_RECONS`: QSM-CI reconstructions.
- `EMTP_REPRO_ROIS`: QSM-CI `repro_rois.json` of the v10 run.

The v10 tables themselves used older scanner IDs, so these scripts need the IDs mapped before they run on them. Final versions of the abstract figures and their code are in `figures/` at tag `ismrm2027-abstract`.
