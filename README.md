# EMTP traveling-brain QSM

Data, analysis and figures for the EMTP traveling-brain QSM calibration study: 6 subjects, 102 acquisitions (bridge and local protocols, 3 runs each; 17 sessions) on 11 scanners at 6 sites from 3 vendors, reconstructed with 1,356 QSM pipelines (QSMxT v12.2.0) on [QSM-CI](https://qsmxt.github.io/QSM-CI/).

The analysis snapshot used for the ISMRM 2027 abstract (72 acquisitions on 6 scanners, 638 pipelines, QSMxT v10.0.0) is tag `ismrm2027-abstract`.

**Analysis notebook (with outputs): [analysis.ipynb](https://github.com/astewartau/emtp-travelling-heads/blob/main/analysis.ipynb)**

Subject IDs are pseudonymised (`s002001`–`s006001`).

## Layout
| Path | Contents |
|---|---|
| `data/acquisitions.csv` | Acquisition → subject, scanner, protocol, run |
| `data/pipelines.csv` | Pipeline → steps and methods, QSM Challenge 2.0 scores |
| `data/regional_chi.csv.gz` | Per pipeline, acquisition and SynthSeg label: voxel count and mean/median/SD χ (ppm, relative to the whole-brain mean). How it was extracted: `extraction/README.md` |
| `data/excluded_maps.csv` | Reconstructions left out as method failures (decision D14) |
| `data/protocols.csv` | Acquisition parameters per acquisition, from the raw sidecars (`scripts/extract_protocols.py`) |
| `data/head_pose.csv` | Head pose per acquisition from rigid registration: motion within the session and repositioning between sessions (`scripts/head_pose.py`) |
| `data/b0_drift.csv` | Field drift between runs of a protocol within a session, from the multi-echo phase (`scripts/b0_drift.py`) |
| `data/image_quality.csv` | Ghosting outside the head and edge sharpness per acquisition (`scripts/image_quality.py`) |
| `data/echo_shift.csv` | Drift during each run, estimated from the echo-to-echo image shift (`scripts/echo_shift.py`) |
| `analysis/followup.py` | Follow-up analyses for the open issues; writes `results/followup/` |
| `analysis/emtp.py` | Pair definitions, orthogonal fits, per-pipeline summaries, sources of variability |
| `analysis/abstract_numbers.py` | Writes `results/`: the headline values (`numbers.json`), pair fits, per-pipeline medians, spread tables |
| `docs/decisions.md` | Analysis decisions since the abstract, each with the alternative not taken |
| `followup.ipynb` | Walk-through of the follow-up analyses, with code written to read like the maths: how each pair type is defined, and for every follow-up figure the question, calculation, checks against `results/followup/followup.json` and caveats (rebuild: `python analysis/build_followup_notebook.py`; source `analysis/followup_walkthrough.py`, notation `analysis/notation.py`, plots `figures/src/followup_plots.py`, figures in `figures/followup/`) |
| `analysis.ipynb` | Walk-through of the analysis with outputs: dataset, regions per fit, agreement, sources of variability, key results and Figures 1–5 (rebuild: `python analysis/build_notebook.py`) |
| `figures/` | Figures 1–5 of the abstract (v10 data, kept unchanged); `figures/v11/`: the same figures on the v11 data; `figures/v12/`: on the current (v12.2) data; sources in `figures/src/` |
| `analyses/` | Every analysis since v11, one dated folder each: code, result tables and plots (see `analyses/README.md`) |

## Reproduce
```
python -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python analysis/abstract_numbers.py
cd figures/src
../../.venv/bin/python fig3_agreement.py
../../.venv/bin/python fig4_sources_of_variability.py
./render_fig1.sh                           # Figure 1 (headless Firefox)
../../scripts/fetch_figure2_data.sh && ../../.venv/bin/python fig_images.py   # Figure 2 (inputs not in git)
../../.venv/bin/python fig_qsmci.py        # Figure 5 from data/qsmci_screenshot; shots4.js recaptures it (Node + Playwright)
```
The current-data versions in `figures/v12/` (and the v11 ones in `figures/v11/`, the same way with `v11`): `fig3_agreement.py v12`, `fig4_sources_of_variability.py v12`, `fig_images.py v12` (fields and QSM of the current run in `data/figure2/v12/`, from the QSM-CI volumes), `node shots4.js v12 && fig_qsmci.py v12`, and Figure 1 from `fig1_study_design_v12.html` (`node render.js "$PWD/fig1_study_design_v12.html" "$PWD/../v12/fig1_study_design.png"`).

## Data version
QSM-CI harmonization run v12.2 (QSMxT v12.2.0, QSM.rs v0.44.0, November 2026): 1,356 pipelines × 102 acquisitions. Changes from v11 (details in `docs/decisions.md`, D10–D13):
- 364 pipelines added (background-removal mask-erosion and rim variants, NDI and WH-QSM weighting variants, with ROMEO and Laplacian field mapping); 4 removed (deconvolved V-SHARP with INR-QSM and MoDIP).
- Laplacian field mapping removes the echoes' phase offsets (MCPC-3D-S) first.
- The 8-echo local protocols on the site 3 and site 5 Prismas have a bipolar readout and are now corrected for it (as the site 3 MR750w already was).
- ROMEO in QSMxT v12.2.0 unwraps in template mode, which leaves small clusters of unwrapping errors that some pipelines amplify (learned inversions, HARPERELLA); fixed in QSMxT's next release (QSMxT#625).
- xQSM did not finish on one shard of one acquisition (s005001-site5-prisma-local-run2), so a few xQSM cells there are missing.

Head pose, field drift, echo shift and image quality (`data/head_pose.csv`, `b0_drift.csv`, `echo_shift.csv`, `image_quality.csv`) still cover the first 72 acquisitions only. `figures/fig*.png` and `analysis.ipynb` are the abstract's (v10 data, QSMxT v10.0.0) and stay as they were; `figures/v11/` has Figures 1–5 on the v11 data and `figures/v12/` on the current data. Rebuilding `analysis.ipynb` uses the current data.
