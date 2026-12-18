# Analyses since v11

Every analysis made on the EMTP data after the v11 release of this repo, one folder each, named by the date the work started. Each holds the code as it ran, the result tables and the plots. Not included: imaging data and reconstructions (NIfTI), images of brains, and anything that identifies a subject or a site.

The scripts ran in a private work tree. Paths to it are written as `$EMTP_WORK` (that tree's `work/` folder) and `$EMTP_SCRATCH` (the HPC scratch space). Most scripts read the regional values that are in `data/regional_chi.csv.gz` (v12.2) or the QSM-CI harmonization payload (`results/repro*.json` in [QSM-CI](https://github.com/QSMxT/QSM-CI)), so they can be pointed at this repo's data instead. IDs are site-numbered throughout (`site<N>-<model>`).

| Folder | What it is |
|---|---|
| `2026-11-16-bridge-vs-local-loso/` | Leave-one-subject-out check of the bridge-vs-local comparison on the local protocols that differ from the bridge (issue #14), on v11. |
| `2026-11-20-signal-erode/` | Whether QSMxT's signal-based mask erosion before background removal helps (i)HARPERELLA on the travelling heads: scores per scan and setting (the map figures are not included). |
| `2026-11-25-v12.2-campaign-comparisons/` | The v12.2 campaign against the previous results (update B): first tranche (likely UKB-study candidates), the full matrix, and the final harvest, per pipeline and summarised by field mapping, background removal and dipole inversion. |
| `2026-11-30-meeting-analyses/` | The analyses behind the 30 Nov 2026 group meeting on v12.2: the full pipeline set (`all542/`), the "good algorithms" set (top simulation performers, `goodalgo/`), the corrected protocol classes (`classes252/`, `REPORT.md`), the final set (`final/`), toolbox pipelines (`toolbox/`), pipeline conversion on the v11 set (`conversion-v11set/`), protocol types, and the plots shown (`figs/`, `figs-out/`). |
| `2026-11-30-meeting-number-checks/` | Independent re-computation of the numbers quoted at that meeting (fits, convergence, algorithm scores, regions). |
| `2026-12-01-harperella-individual-steps/` | iHARPERELLA run step by step on selected acquisitions, to see where the ROMEO template-mode unwrapping errors enter (voxel and regional analysis). |
| `2026-12-01-simulated-protocols-pilot/` | Protocols simulated from every bridge scan (2 mm slices, single echo at TE 17 ms, dual echo, a UK Biobank-like protocol) through 61 pipelines: how protocol changes affect agreement. `campaign-fix/campaign_tables_fix.md` holds the current results (after a pipeline masking fix); `campaign/` is the first version. |
| `2026-12-05-summary-figures/` | Figures for the project summary slides (agreement overview, heatmap of Laplacian pipelines, simulated-protocol scatter). |
| `2026-12-14-meeting-xxi-actions/` | Follow-ups from group meeting XXI: MPM details on the site 2 protocol figure, and the single-echo and anisotropic simulation summaries. |
