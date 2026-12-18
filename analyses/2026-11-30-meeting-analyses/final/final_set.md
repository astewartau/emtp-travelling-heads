# EMTP final pipeline set: one setting per method (30 Nov 2026)

Ashley's decision: from now on results are reported on the **final set**, with the top 10 % ("good", 54) and the
toolbox pipelines (6) shown separately. The 1,356-pipeline v12.2 matrix also holds experiment variants (mask-erosion
dose checks, alternate rims, parity and parameter versions) that were used to choose settings; they are dropped here.

**Final set = 542 pipelines** (list: `final_set.txt`; numbers: `final_numbers.json`, from `analyse_final.py`).

## Rule

For each method, keep the setting QSMxT runs today: QSM.rs `*Params::default()` (QSMxT CONTRIBUTING P2), unless a
QSM.rs **Recommended** rule (preselected in QSMxT's advice pop-up, TUI and qsmbly; `--accept-recommendations` on the
CLI) changes it. HARPERELLA is the exception: its setting is Ashley's choice (table below). **Suggested** and
**Reference** (authors') rules are not preselected, so they do not change the crossed set. Crossed as the matrix
crosses them (field map x background removal x dipole inversion, field map x combined method, end-to-end alone).
Plus the original authors' own end-to-end pipelines, one each, in the authors'-settings version (repro_campaign.yml
`chain` entries).

Sources: QSM.rs 780eeeb (`src/pipeline/rules.rs`, `src/bgremove/*.rs`, `src/inversion/*.rs`), QSMxT v12.2.0-7
(`CONTRIBUTING.md` P2/P3), `~/code/QSM-CI/scripts/repro_campaign.yml`.

## Per method

| Stage | Method | Kept | Dropped | Why |
|---|---|---|---|---|
| Field map | ROMEO, Laplacian | `romeo-qsmrs`, `laplacian-qsmrs` | (authors' field maps only in their chains, below) | defaults |
| BFR | V-SHARP | `vsharp-qsmrs` | `.deconv`, `.qsmjl` | default no longer deconvolves (#416, as in QSMxT); `.deconv` is the simulation-tuned variant, `.qsmjl` QSM.jl parity |
| BFR | PDF | `pdf-qsmrs.parity` (300 CG iterations) | `pdf-qsmrs` (30), `.erode3` | QSM.rs default n_cg 30 (PDF.m); Recommended rule `pdf.cg-iterations` = 300, preselected in QSMxT |
| BFR | iHARPERELLA | `iharperella-qsmrs.wholerim` | base (STI rim), `.erode1`, `.erode3`, `.wholerim-erode3` | Recommended rule `iharperella.whole-rim` (measured, #438) |
| BFR | HARPERELLA | `harperella-qsmrs.erode3` (whole rim, mask eroded 3 voxels first) | base (whole rim, the default), `.sti` (v11 default) | Ashley's choice (18 Dec 2026): HARPERELLA spreads errors from the outer voxels of the brain mask across the brain, which leaves a broad residual on several scanners; eroding the mask 3 voxels first about halves it |
| BFR | iSMV | `ismv-qsmrs` (Wen 2014, default) | `.qsmjl` | QSM.jl parity variant |
| BFR | LBV | `lbv-qsmrs` | `.erode3` | erosion dose check |
| BFR | RESHARP, SHARP, BFRnet, iQFM | base | none | single setting in the matrix |
| Dipole | STAR-QSM | `star-qsmrs` (pad [8 8 20], STI Suite GUI) | `.sti` (first TE, pad 12, STI script) | default; `star.padding` default already matches the GUI |
| Dipole | HEIDI | `heidi-qsmrs` (double-precision denoise) | `.parity` (ITK float) | `heidi.denoise-itk-float` is a Reference rule, not preselected |
| Dipole | NDI | `ndi-qsmrs` | `.maskp999` | `ndi.weight-norm-in-vivo` is Suggested (not preselected) |
| Dipole | WH-QSM | `whqsm-qsmrs.flatinmask` | base (flat) | Recommended rule `whqsm.flat-in-mask` (decision 120) |
| Dipole | other 22 CPU methods | base | none | single setting |
| Dipole | INR-QSM, MoDIP (GPU) | after V-SHARP only | after PDF (30 it.) | the matrix runs them after `pdf-qsmrs` (not QSMxT's PDF setting) and `vsharp-qsmrs` |
| Combined | TFI, TGV, QSMART | base | `.parity` | parity knobs (MEDI kernel/single precision, TGV package reference, QSMART offset grid = Reference rule) |
| Combined | autoQSM, NeXtQSM | base | none | single setting |
| End-to-end | iQSM, iQSM+, UK Biobank | as is | none | |

Crossed: 2 field maps x 10 BFR x 26 CPU dipoles = 520; + 4 GPU (2 field maps x V-SHARP x 2); + 10 combined
(2 field maps x 5); + 3 end-to-end; + 5 authors' pipelines = **542**.

## Authors' own pipelines (9 chains in the matrix, 5 kept)

| Authors' pipeline | Kept | Dropped |
|---|---|---|
| MEDI toolbox, PDF + MEDI | `fit-ppm-complex-qsmrs.parity+pdf-qsmrs+medi-qsmrs` (PDF.m's 30 iterations) | `+pdf-qsmrs.parity+medi` (QSMxT's 300) |
| MEDI toolbox, TFI | `fit-ppm-complex-qsmrs.parity+tfi-qsmrs.parity` | `+tfi-qsmrs` |
| STI Suite, iLSQR | `laplacian-qsmrs.sti+vsharp-qsmrs+ilsqr-qsmrs` | none |
| STI Suite, STAR-QSM | `laplacian-qsmrs.sti+vsharp-qsmrs+star-qsmrs` (GUI settings) | `+star-qsmrs.sti` (script settings) |
| QSMART | `laplacian-qsmrs.qsmart+qsmart-qsmrs.parity` | `+qsmart-qsmrs` |

These are the toolbox-slide versions, so 4 of the 6 toolbox pipelines are in the final set as is, and UK Biobank
(end-to-end) is the fifth. The sixth toolbox pipeline, HEIDI (`romeo+vsharp+heidi-qsmrs.parity`), is not: the
final set has HEIDI at QSMxT's setting (`heidi-qsmrs`), crossed.

## Ambiguous, flag to Ashley

1. **"Default or recommendation".** PDF 300 iterations, iHARPERELLA whole rim and WH-QSM flat-in-mask are QSM.rs
   Recommended rules: preselected in the TUI/qsmbly, but the plain CLI runs the `*Params::default()` (PDF 30, STI
   rim, flat) unless `--accept-recommendations`. I took the recommendation. The strict CLI reading swaps those
   three slugs (same count, 542).
2. **STI Suite has two authors' pipelines** (iLSQR and STAR-QSM), so 5 authors' pipelines are kept, not 4. For
   STAR-QSM the GUI version (pad [8 8 20], as the toolbox slide) is kept over the script version (`star-qsmrs.sti`);
   both are the authors' settings.
3. **MEDI toolbox chain keeps PDF at 30 iterations** (the authors' PDF.m), while the crossed set uses 300
   (QSMxT's recommendation). Consistent with "authors' settings" for chains, but the two PDFs differ.
4. **INR-QSM and MoDIP after PDF dropped** (4 pipelines) because the matrix ran them only with 30-iteration PDF.
   Keeping them would make 546.
5. **HEIDI**: the final set has the double-precision denoise (QSMxT's run setting); the toolbox slide used the ITK
   float parity version. Not added as a separate authors' pipeline (it uses QSMxT's ROMEO + V-SHARP upstream).
6. **iQFM** is a combined unwrap + background removal but is crossed in the matrix like a BFR option
   (romeo/laplacian x iQFM x dipole); kept as crossed.
7. Mask: every pipeline still uses the shared HD-BET mask; no per-method mask rule (e.g. `tfi.mask-bet`,
   `bfrnet.mask-bet`, Reference rules) is reflected.

## BFR family share (of each set's pipelines)

| BFR family | Final (542) | All (1,356) |
|---|---|---|
| (i)HARPERELLA | 104 (19.2 %) | 480 (35.4 %) |
| V-SHARP | 58 (10.7 %) | 187 (13.8 %) |
| PDF | 53 (9.8 %) | 186 (13.7 %) |
| iSMV, LBV | 52 each (9.6 %) | 120 each (8.8 %) |
| BFRnet, iQFM, RESHARP, SHARP | 52 each (9.6 %) | 60 each (4.4 %) |
| Combined BFR + dipole | 12 (2.2 %) | 20 (1.5 %) |
| End-to-end | 3 (0.6 %) | 3 (0.2 %) |

Overlap: 36 of the 54 good pipelines are in the final set; 5 of the 6 toolbox pipelines.
