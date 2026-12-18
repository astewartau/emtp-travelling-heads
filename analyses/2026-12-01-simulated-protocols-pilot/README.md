---
goal: pilot of simulated acquisition protocols from the EMTP bridge data (sim2mm, simukb, simde, simse17 × the 61-pipeline set), to see whether simulated protocols reproduce the real local-vs-bridge and inter-scanner differences; local analysis of the Bunya campaign results and the deck figures
status: waiting
updated: 2026-12-14
kind: consequential
backup: OneDrive research/projects/travelling-heads/2026-12-01-simulated-protocols/ (copied 2026-12-14): vm-analysis/ (this folder's scripts, tables and deck-figs-fix), bunya-campaign-results/ and bunya-pilot-results/ (the Bunya aggregates)
inputs: ../2026-10-27-v12/meeting-figs/repo-v12/data/regional_chi.csv.gz (v12.2 real-protocol regional values); Bunya campaign ROI rows (campaign/sim_rois.csv, campaign-fix/sim_rois_fix.csv, campaign-fix/runs/)
code: analyse.py, perscanner.py (first look, s004001 site4-skyra and s002001 site2); campaign/analyse_campaign.py (all 204 acquisitions); campaign-fix/{merge,compare_fix,per_pipe,locals}.py (after the QSM-CI _valid_mask fix); deck-figs*/simfigs.py. Run with ../2026-10-27-v12/meeting-figs/venv/bin/python -I.
outputs: tables.md (first look); campaign/campaign_tables.md + per_pipeline.csv (2 Dec); campaign-fix/campaign_tables_fix.md + per_pipeline.csv (6 Dec, current); deck-figs/ (2 Dec figures, superseded); deck-figs-fix/ (6 Dec figures, current); romeo_check*.json (single-echo ROMEO check)
owner: EMTP session (orchestrator's EMTP worker)
privacy: private-emtp (unpublished EMTP results; site-numbered IDs only)
---
# 2026-12-01-simprot-pilot

Moved here on 2026-12-14 from `~/work/2026-12-01-simprot-pilot` (it was loose at the top of `~/work`).

Plan, design and full results: `~/work/handovers/2026-12-01-emtp-simulated-protocols-plan.md` (§9 campaign results). The simse17 ROMEO deficit turned out to be a QSM-CI masking artefact (`_valid_mask` turning exact-zero field voxels into mask holes). That is in `~/work/handovers/2026-12-03-emtp-romeo-single-echo.md`, and the corrected numbers are in `campaign-fix/`.

Current results are `campaign-fix/campaign_tables_fix.md` and `deck-figs-fix/`. `campaign/` and `deck-figs/` are the 2 Dec versions, kept for comparison.

In the 61-pipeline set HARPERELLA is `harperella-qsmrs.erode3` (decision D15). The two HARPERELLA + MEDI pipelines were run with it on all 204 simulated acquisitions, using the same code as the fix rerun; their rows are at the end of `campaign-fix/sim_rois_fix.csv.gz`, and `campaign-fix/` and `deck-figs-fix/` use them. The plain `harperella-qsmrs` rows stay in the table; `campaign/` uses them.

Still used by `../2026-12-14-meeting-xxi-actions/v3_fixed.py` (single-echo and anisotropic summaries for the 15 Dec regroup). The status is `waiting` because the plan is a proposal: the full simulated-protocols run waits on the group's decision after the pilot report.
