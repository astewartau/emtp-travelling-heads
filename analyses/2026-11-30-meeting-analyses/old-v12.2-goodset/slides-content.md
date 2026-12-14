# EMTP travelling heads: group meeting 30 Nov 2026, slide content

**Instructions for the slide-building chat:** Build a slide deck from this text. One slide per `##` heading, in order. Use the body text as written (short lines, keep the numbers exactly). Put each "Interpretation:" line in its own clearly marked box, visually separate from the results. Show "Status" as a small footer line or badge. Place the listed figure files (uploaded with this text) on the slide they are listed under. Put the "Speaker notes" text in the slide's speaker notes, not on the slide. Plain, readable styling; no decorative images.

Conventions used throughout (put on the definitions slide only):
- |a − 1|: deviation from 1 of the orthogonal-fit slope between two scans' regional χ (SynthSeg regions). Per pipeline: median over all its scan pairs (the value QSM-CI publishes); then median over pipelines.
- All numbers are v12.2 (QSMxT v12.2.0, 1,356 pipelines × 102 acquisitions, finished 25 Nov) unless marked v11. "v11": the previous results as published on QSM-CI.
- "Top 10 %": the top 10 % of pipelines by full-pipeline simulation XSIM (decision D9), on the v12.2 simulation scores: 55 pipelines.
- Scanners are named siteN-model. Subjects are s002001–s006001.

Figure files (all in `figures/`):
`study_design_v11.png`, `v12_by_fieldmap.png`, `v12_sd_of_a.png`, `v12_loa_corrected.png`, `v12_protocol_corrected.png`, `v12_calibration_loso.png`, `v12_pipeline_conversion_good.png`, `v12_vendor_pairs.png`, `v12_without_run1.png`, `v12_bridge_vs_local_differing.png`, `romeo_mode_qsmnet.png`, `romeo_mode_pilot.png`, `protocol_overview.png`, `v11_qc_romeo_vsharp_ilsqr.png`, `v11_qc_romeo_pdf_rts.png`

---

## EMTP travelling heads: progress since 10 November

Group meeting, 30 November 2026

- All 17 sessions (102 acquisitions, 11 scanners, 6 sites, 3 vendors) reconstructed with 1,356 pipelines on QSMxT v12.2
- Answers to the questions from 10 November (GitHub issues #1–#15), all on v12.2
- Proposals for decision, discussion items, timeline

**Figure:** `study_design_v11.png` (design is unchanged; the "996 pipelines" in panel C is the v11 count, now 1,356)

**Speaker notes:**
This is the update on the travelling-heads study since the meeting on the 10th of November. Everything has been re-run on QSMxT version 12.2: all 17 sessions, 102 acquisitions, 11 scanners at 6 sites, with 1,356 pipelines, and every analysis from last time has been recomputed on it. I'll go through each question with what we did and the answer, then a ROMEO finding that affects some of the numbers, then items to discuss and proposals for decision.

---

## Summary: what changed since 10 November

- **Full re-run on QSMxT v12.2** (finished 25 Nov): median inter-scanner |a − 1| 5.7 → 5.3 %; test-retest 2.0 → 2.1 %; local vs bridge 4.6 → 4.9 %
- **Laplacian chains improved** (phase offsets now removed): inter-scanner 5.9 → 4.9 %. Previously diverged Laplacian + PDF chains: 82–90 % → 17–20 %
- **ROMEO chains slightly worse** (5.5 → 5.8 %): a ROMEO default in v12, fixed for the next release (see ROMEO slide)
- **Bipolar readout correction** now applied to the 9 eight-echo Prisma local runs (site3-prisma, site5-prisma), as already for site3-mr750w
- **Site-numbered IDs** (siteN-model) for all acquisitions; no site names in any ID, label or file
- All 10 Nov conclusions hold on v12.2: no general bridge advantage (it rests on one subject, s002001); calibration gives no out-of-sample gain; pipeline is the largest source of variation
- **New:** with the v12.2 simulation scores, half of the "top 10 %" pipelines fail on the single-echo locals (see #14)

**Interpretation:** the headline numbers moved by less than half a point. The software changes matter for specific pipeline families, not for the study's conclusions.

**Status:** v12.2 results published on QSM-CI (QSM-CI#466 merged 25 Nov).

**Figure:** `v12_by_fieldmap.png`

**Speaker notes:**
The re-run on version 12.2 finished on the 25th and is now on QSM-CI. Across all 1,356 pipelines, median inter-scanner deviation went from 5.7 to 5.3 percent, test-retest from 2.0 to 2.1, and local versus bridge from 4.6 to 4.9. The gain is in the Laplacian chains, which now remove phase offsets; Laplacian plus PDF chains that had diverged at 82 to 90 percent are now at 17 to 20. ROMEO chains got slightly worse, which is one ROMEO default that's already fixed for the next release. The nine eight-echo Prisma local runs turned out to be bipolar and are now corrected. Every conclusion from last time holds on the new numbers. One new thing: the set of "good" pipelines by simulation score changed, and half of the new set fails on the single-echo local protocols. I'll come back to that.

---

## #1 Add the five pending sessions and re-run all pipelines

**Asked (10 Nov):** finish the re-run on all 17 sessions first; #14 depends on it.

**Done:**
- v11 re-run on all 17 sessions: 12 Nov
- v12.2 re-run of everything (1,356 pipelines × 102 acquisitions): 25 Nov. One xQSM shard of one acquisition (s005001-site5-prisma-local-run2) did not finish; those cells are missing
- Pilot dataset (23 acquisitions) also re-run on v12.2
- All follow-up analyses (#2–#14) recomputed on v12.2 regional values, 25 Nov

**Answer:** every session is reconstructed with one software version, and every analysis uses it.

**Status:** done; published on QSM-CI. The analysis repository on GitHub is still on v11; the v12.2 version exists locally and goes in with the next repository update (not scheduled).

**Speaker notes:**
The re-run on all 17 sessions was done on version 11 on the 12th, and again on version 12.2, finished on the 25th. One shard of xQSM on one acquisition didn't finish, so those few cells are missing. The pilot dataset was re-run too. All the follow-up analyses have been recomputed on the version 12.2 regional values with the same code, so every number in this talk is version 12.2 unless I say otherwise.

---

## #2 Scan-rescan: SD of the slope and pair order

**Asked:** the sign of a depends on which scan is x. Randomise or symmetrise the order for the SD of a. Present test-retest as a noise check, not the main protocol comparison.

**Done:** orthogonal fit is symmetric (swapping x and y gives 1/a), so ln a only changes sign. SD computed on ±ln a.

**Answer (median over 1,356 pipelines):**

| Test-retest | median \|a − 1\| | SD of a (order symmetrised) | mean a − 1 |
|---|---|---|---|
| Bridge | 2.4 % | 3.6 % | −0.2 % |
| Local | 1.8 % | 3.2 % | +0.2 % |

- Pair order changes the SD of a by ≤ 0.1 points
- Both measures rank the protocols the same way. Median |a − 1| stays primary (D1), SD of a secondary
- Inter-scanner, for scale: 5.1 % bridge, 5.8 % local; IQR across scanner pairs 5.7 / 6.1 %

**Interpretation:** pair order does not matter. Test-retest is a noise floor (~2 %), well below inter-scanner deviation (~5 %), and the spread between scanner pairs is as large as the median.

**Status:** done.

**Figure:** `v12_sd_of_a.png`

**Speaker notes:**
The orthogonal fit is symmetric, so swapping the two scans turns a into one over a, and the log of a just changes sign. Symmetrising the order changes the SD of a by at most a tenth of a point. Bridge test-retest is 2.4 percent median deviation and 3.6 percent SD of a; local is 1.8 and 3.2. There is no systematic drift between rescans. Both measures rank the protocols the same way, so median absolute deviation stays the primary measure. Test-retest is a noise floor at about 2 percent, against about 5 percent between scanners, and the spread across scanner pairs is about as large as the median itself.

---

## #3 and #4 Limits of agreement and the Fig. 4 bars after slope correction

**Asked (Oct):** compute limits of agreement (LoA) after removing the fitted scaling; define the Fig. 4 protocol bar and correct it for scaling between protocols.

**Answer:**
- Slope correction shrinks the LoA by only 5–7 %: inter-scanner bridge ±18.4 → ±17.1 ppb, local ±17.4 → ±16.2 ppb; test-retest bridge ±9.4 → ±8.9 ppb, local ±7.1 → ±6.6 ppb
- Protocol bar = SD across bridge and local of the run-averaged regional χ (same subject and scanner). Local-to-bridge transforms are near identity (median a 0.99, IQR 0.95–1.03)
- After the transform, protocol SD is at rescan level: caudate 2.8 → 2.3 ppb, pallidum 3.7 → 2.0 ppb (rescan 1.3–2.8 ppb)
- Scanner bar after a per-scanner transform: pallidum 6.2 → 2.0 ppb (bridge), 6.5 → 2.0 (local); caudate 3.2 → 3.4 (bridge), 4.0 → 3.9 (local)

**Interpretation:** most disagreement is region-specific scatter, not a global scale. In-sample transforms are a best case.

**Status:** done (decisions D3, D4: corrected LoA secondary; Fig. 4 keeps uncorrected bars).

**Figures:** `v12_loa_corrected.png`, `v12_protocol_corrected.png`

**Speaker notes:**
Removing the fitted scaling from each pair shrinks the limits of agreement by only 5 to 7 percent. Between scanners, bridge goes from plus or minus 18.4 to 17.1 ppb. So most of the disagreement is regional scatter rather than a global scale. For Figure 4, the protocol bar is the SD between the bridge and local run-averaged values for the same subject and scanner. The local-to-bridge transforms are close to identity, and after applying them the protocol spread is at the rescan level. For scanners, a global transform removes most of the pallidum difference, 6.2 to 2.0 ppb, but not the caudate's. These are in-sample, so a best case.

---

## #5 How much variance does a linear calibration remove?

**Asked (Oct):** apply a local-to-bridge calibration learned on other subjects (leave-one-subject-out) and check whether a is stable across subjects.

**Answer (3 scanners with ≥ 2 subjects):**
- Pooled, out-of-sample calibration does not help: |a − 1| 4.6 % uncorrected vs 4.9 % calibrated
- Per scanner: site1-achieva (5 subjects) 4.2 → 4.6 % (better for 35 % of pipelines); site5-mr750 4.7 → 4.1 % (53 %); site5-prisma 6.6 → 5.8 % (52 %)
- In-sample (the subject's own transform): 1.0–1.7 %, so the gap is subject-specific
- SD over subjects of the local-to-bridge slope: 2.8–5.1 %, as large as its distance from 1

**Interpretation:** with local protocols this close to the bridge, there is no stable global factor to calibrate. The small site 5 gains rest on one training subject each.

**Status:** done. Inter-scanner (bridge-to-bridge) calibration out of sample is not testable: only one scanner pair has 2 subjects (see #9).

**Figure:** `v12_calibration_loso.png`

**Speaker notes:**
We learned the local-to-bridge transform on the other subjects and applied it to a held-out subject, on the three scanners that have at least two subjects. Pooled, it doesn't help: 4.6 percent without correction, 4.9 with. On the site 1 Achieva, which has five subjects, it makes things worse for two thirds of pipelines. On the two site 5 scanners it helps about half the pipelines, by under a point, but each of those is learned from a single other subject. The subject's own transform gets to 1 to 1.7 percent, so the remaining difference is specific to the subject or session. The local-to-bridge slope varies between subjects by 3 to 5 percent, as much as it differs from 1. So there is nothing stable to calibrate with these protocols.

---

## #6 Are conversion factors between pipelines global?

**Asked:** redo the conversion on good pipelines only; show the distribution; can conversion reach the scanner level or the rescan floor?

**Answer (top 10 % = 55 pipelines; SD across pipelines, ppb):**

| | none | one factor per pipeline, in-sample | learned on reference bridge only | scanner level | rescan level |
|---|---|---|---|---|---|
| Pallidum | 21.1 | 9.0 | 11.6 | 7.9 | 2.8 |
| Caudate | 11.7 | 8.6 | 8.8 | 4.3 | 2.0 |

- One factor per pipeline roughly halves the pallidum spread; a factor learned on one scanner and protocol transfers to the others
- All 1,356 pipelines: pallidum 32 → 12 (in-sample) / 17 ppb (reference bridge)
- Example from 10 Nov (UK Biobank pipeline to a modern pipeline): ukb-qsm and the UKB-matching chain are in the matrix; that conversion is not done yet

**Interpretation:** conversion brings good pipelines to 1.1–1.5× the scanner level in the pallidum and 2× in the caudate, not to the rescan floor. Using the same pipeline remains tighter than converting.

**Status:** done. UK Biobank conversion example: not scheduled.

**Figure:** `v12_pipeline_conversion_good.png`

**Speaker notes:**
With the top 10 percent of pipelines by simulation score, the spread between pipelines in the pallidum starts at 21 ppb, and one conversion factor per pipeline brings it to 9, or 11.6 if the factor is learned only on the reference bridge. The scanner level is about 8 and the rescan floor about 3. In the caudate it goes from 12 to under 9, against a scanner level of 4.3. So conversion gets good pipelines close to the scanner level in the pallidum and about twice it in the caudate, never to the rescan floor. The UK Biobank example we discussed is possible now that ukb-qsm is in the matrix, but I haven't run it yet.

---

## #7 Sites vs scanners: unit of comparison

**Asked (Oct):** define the unit; report intra-site and inter-site pairs separately.

**Answer (16 scanner pairs):**
- Inter-scanner |a − 1|, bridge / local: intra-site 3.6 / 4.8 % (5 pairs, 4 subjects); inter-site 6.2 / 6.4 % (11 pairs, 6 subjects)
- Same-vendor 2.8 / 4.5 % (4 pairs, 2 subjects) vs cross-vendor 6.4 / 6.6 % (12 pairs, 5 subjects)
- Intra-site pairs are mostly the three Siemens scanners at site 2: site and vendor are confounded
- Only site 1's two scanners share a local protocol; they never share a subject

**Interpretation:** the scanner (with its local protocol) is the unit of comparison; "site" is descriptive only.

**Status:** D5 recorded (keep "site" = institution, label comparisons per scanner). Group confirmation still open: see proposals.

**Speaker notes:**
Comparisons are all made per scanner pair. Intra-site pairs agree better than inter-site pairs, 3.6 versus 6.2 percent on the bridge, but three of the five intra-site pairs are the Siemens scanners at site 2, so this is largely the same-vendor effect. Same-vendor pairs are at 2.8 percent, cross-vendor at 6.4. Site 1 is the only site whose two scanners run the same local protocol, and no subject was scanned on both. Our working choice is to keep "site" for the institution and label every comparison per scanner. That still needs the group's agreement.

---

## #8 Inter-scanner agreement by vendor

**Asked:** compare reproducibility by vendor; use the new same-vendor Siemens pairs to test the cross-vendor effect.

**Answer (inter-scanner median |a − 1|, bridge / local, all 1,356 pipelines):**
- Siemens vs Siemens, same site (3 pairs, 1 subject): 2.3 / 4.4 %
- Philips vs Philips (1 pair, 1 subject): 4.5 / 4.7 %
- Philips vs Siemens (7 pairs, 5 subjects): 6.2 / 7.3 %
- GE vs Philips (3 pairs, 3 subjects): 7.0 / 5.5 %
- GE vs Siemens, same site (2 pairs, 3 subjects): 5.7 / 5.7 %
- Test-retest by vendor: Philips 1.9 %, Siemens 2.3 %, GE 2.3 %

**Interpretation:** same-vendor pairs agree best, as on v11. Pairs with GE are worst on the bridge but not on the local protocols (v11: worst on both). Same-vendor pairs come from 2 subjects, so vendor and subject are confounded. Test-retest differs little by vendor.

**Status:** done.

**Figure:** `v12_vendor_pairs.png`

**Speaker notes:**
Same-vendor pairs still agree best: the three Siemens scanners at site 2 at 2.3 percent on the bridge, and the Philips pair at 4.5. Philips versus Siemens is at 6.2, and GE versus Philips at 7.0 on the bridge. One change from v11: pairs with a GE scanner are no longer the worst on the local protocols, only on the bridge. All the same-vendor pairs come from two subjects, so vendor and subject can't be separated. Test-retest is similar across vendors, 1.9 to 2.3 percent.

---

## #9 Repositioning vs scanner effects

**Asked:** out-of-sample scanner-to-scanner calibration needs ≥ 2 subjects on the same scanner pair. Note it as a limitation.

**Answer (head pose, first 72 acquisitions):**
- Head orientation to B0 differs by 2.5–15° between sessions (median ~9.5°), ~0.5° within a session
- No consistent relation with inter-scanner |a − 1| (session-level Spearman ρ +0.31 bridge, −0.17 local); orientation is confounded with vendor
- Within sessions: orientation change vs test-retest ρ −0.12 (bridge), −0.08 (local)
- Only one scanner pair (site5-mr750 vs site5-prisma) has 2 subjects

**Interpretation:** repositioning cannot be separated from scanner effects with this design. Out-of-sample scanner calibration is untestable on current data: a stated limitation.

**Status:** limitation recorded. A repositioned same-scanner rescan and ≥ 2 subjects per scanner pair are part of the acquisition proposal (proposal 1). Head pose for the 30 October-session acquisitions not yet extracted (needs the raw images; not scheduled).

**Speaker notes:**
Between sessions the head orientation relative to B0 changes by 2.5 to 15 degrees, and within a session by about half a degree. There is no consistent relation with inter-scanner deviation, correlations of plus 0.3 on the bridge and minus 0.2 on the local protocols, and the largest angles are the GE sessions, so orientation and vendor are confounded. And as we said last time, calibrating scanner to scanner and testing it on a new subject needs two subjects on the same scanner pair, which only the site 5 MR750 and Prisma pair has. This goes in the paper as a limitation, and it is the main reason behind the acquisition proposal later.

---

## #10 Bridge protocol: rescan noise and the first-run effect

**Asked (Oct):** separate rescan noise from inter-scanner differences; find out why the bridge is noisier.

**Answer:**
- The bridge's higher rescan noise is a first-run effect. Test-retest: bridge 2.4 % all pairs, 2.0 % without run 1; local 1.8 / 1.9 %
- Bridge run 1 is the odd run in 11 of 17 sessions (chance ≈ 6)
- Rescan noise is a small part of inter-scanner deviation: systematic part 7.6 % bridge, 11.1 % local vs noise 3.2–3.6 %. Run-averaged: bridge 4.5 % vs local 5.5 %, bridge lower for 63 % of pipelines
- Ruled out as causes (no relation with how odd run 1 is in χ): head motion, B0 drift between runs, ghosting (ρ 0.01), coverage. Within-run drift: not supported, not excluded (ρ −0.41 to +0.15 by axis)

**Interpretation:** without run 1 the bridge is as repeatable as the local protocols. A dummy scan or randomised run order would test the cause.

**Status:** analysis done. Cause untestable with the current design; dummy scan is in the acquisition proposal. Raw-image checks cover the first 72 acquisitions.

**Figure:** `v12_without_run1.png`

**Speaker notes:**
The bridge's higher rescan noise comes from its first run. Bridge test-retest is 2.4 percent with all pairs and 2.0 without run 1, the same as local at 1.8 to 1.9. Run 1 of the bridge is the odd run in 11 of 17 sessions. Rescan noise is small next to the systematic inter-scanner part, so it doesn't change the bridge-versus-local comparison. We ruled out motion, field drift between runs, image quality and coverage. What's left is drift during the run or physiological settling, which this design can't separate. A dummy scan before the first bridge run, or randomising the order, would settle it.

---

## #11 Manual QC of a pipeline subset and a fixed reference pipeline

**Asked:** visually review common pipelines; check the conclusions hold within them; report one fixed reference pipeline.

**Answer (visual QC on v11 maps, run 1 of all 17 sessions):**
- Pass on every session: ROMEO + V-SHARP + iLSQR (QSMxT default), Laplacian + V-SHARP + iLSQR, Laplacian + V-SHARP + STAR-QSM, ROMEO + PDF + MEDI
- ROMEO + PDF + RTS: strong background residual on the s002001 site 2 single-echo locals and s005001 site5-mr750 locals
- ROMEO + TGV: consistent but too blurry
- Conclusions held within the 4 passing pipelines: rescan, protocol and scanner effects 1–4 ppb; pipeline and between-subject spread ~10× larger (v11)

**v12.2 values (inter-scanner / test-retest / local vs bridge):**
- QSMxT default 4.4 / 1.4 / 2.5 % (v11: 3.5 / 1.6 / 2.5; ROMEO default, see ROMEO slide)
- Laplacian + V-SHARP + iLSQR 3.2 / 1.8 / 2.3 %
- ROMEO + PDF + MEDI 5.0 / 2.0 / 3.1 %

**Interpretation:** the passing pipelines support the main conclusions. The reference pipeline choice is a proposal (proposal 2).

**Status:** QC done on v11 maps. QC of v12.2 maps not done; not scheduled.

**Figures:** `v11_qc_romeo_vsharp_ilsqr.png`, `v11_qc_romeo_pdf_rts.png` (v11 maps)

**Speaker notes:**
We looked at six common pipelines on run 1 of every session, bridge and local, on the v11 maps. Four are good on every session: the QSMxT default, Laplacian with V-SHARP and iLSQR, Laplacian with V-SHARP and STAR-QSM, and ROMEO with PDF and MEDI. ROMEO with PDF and RTS leaves a strong background residual on the single-echo site 2 locals and the site 5 MR750 locals, and ROMEO with TGV is too blurry. Within the four that pass, the conclusions held. On v12.2, the QSMxT default moved from 3.5 to 4.4 percent between scanners because of the ROMEO default on the next slide; Laplacian with V-SHARP and iLSQR is at 3.2. The v12.2 maps haven't been checked by eye yet.

---

## ROMEO in v12.2: template-mode unwrapping errors, and the fix

**Finding:** v12's ROMEO default (template mode, temporal_uncertain_unwrapping = 0) leaves small clusters of whole-cycle errors in late echoes: near sinuses, along veins, near the mask edge (0.15–0.30 % of brain voxels).

**Effect on EMTP (v12.2):**
- QSMxT default chain inter-scanner 3.5 → 4.4 % (v11 → v12.2, as published on QSM-CI)
- QSMnet / QSMnet+ on ROMEO fields: up to 41 % local vs bridge (ROMEO + iSMV + QSMnet+). Laplacian + QSMnet chains unchanged
- Pilot dataset: ROMEO + HARPERELLA chains 9–15 % → 38–48 %. V-SHARP chains unaffected

**Fix:** temporal_uncertain_unwrapping = 0.5 (ROMEO.jl's own API default), now QSMxT's default on main:
- Default chain: inter-scanner −1.0 point (4.47 → 3.43 %, on the 23 Nov run before the Prisma bipolar correction)
- QSMnet+ (V-SHARP) local vs bridge 26.1 → 6.4 %; QSMnet 12.7 → 6.4 %
- Pilot: HARPERELLA + STAR 42.4 → 21.3 % (individual mode 10.9 %)
- Not a porting error: QSM.rs matches ROMEO.jl voxel for voxel

**Interpretation:** v12.2 numbers for QSMnet and HARPERELLA on ROMEO fields reflect this default, not the methods. Networks without outlier handling amplify a few wrong voxels; regularised inversions are robust to them.

**Status:** fix merged on QSMxT main (QSMxT#625), in the next release (prep from 1 Dec; release date not set). Template mode + HARPERELLA still to investigate in release prep (0.5 halves that damage). v12.2 results are published as they are, with a note.

**Figures:** `romeo_mode_qsmnet.png`, `romeo_mode_pilot.png`

**Speaker notes:**
Version 12 switched ROMEO to template mode by default. With its temporal-uncertain-unwrapping option at zero, it leaves small clusters of whole-cycle errors in the late echoes, near the sinuses, along veins and at the mask edge, about 0.2 percent of brain voxels. Most pipelines don't care, but the QSMxT default chain went from 3.5 to 4.4 percent between scanners, and QSMnet on ROMEO fields went up to 41 percent local versus bridge. On the pilot dataset, HARPERELLA chains went from 9 to 15 percent to 38 to 48. Setting the option to 0.5, which is ROMEO's own API default, fixes most of it: about one point better on the default chain, and QSMnet+ from 26 to 6.4 percent. It's the default on main and goes into the next release. HARPERELLA is only halved, so that's still being looked at. For the paper: these regressions are a ROMEO setting, not the networks or HARPERELLA, and deep-learning inversions are sensitive to a handful of bad field voxels.

---

## #12 Extend the range of acquisition protocols

**Asked (10 Nov):** new acquisitions only if the protocols that already differ from the bridge behave differently (#14). Candidates: UK Biobank protocol, anisotropic single-echo SWI, 3D-EPI; account for the ~1-month gap.

**Answer:** the condition is met only through one subject (s002001, site 2 single-echo locals); see #14. Without that subject bridge and local are even.

**Interpretation:** the protocol case for new acquisitions is weak; the calibration case (≥ 2 subjects per scanner pair, #9) still stands.

**Status:** for decision today: proposal 1.

**Speaker notes:**
Last time we agreed to ask for new acquisitions only if the existing protocols that differ from the bridge behave differently. They do, but only through one subject, the site 2 single-echo locals. Without that subject, bridge and local are even. So the protocol argument for new scans is weak. The calibration argument still stands, because we can't test scanner-to-scanner calibration out of sample with one subject per pair. That's the first proposal at the end.

---

## #14 Bridge vs local on the local protocols that differ from the bridge

**Asked:** repeat the bridge-vs-local analyses on the local protocols that differ substantially (D8: single-echo, or voxel volume ≤ 0.67× or ≥ 1.5×): site 2 ×3 (single echo, 0.8 mm), site4-skyra (2 mm slices), site5-prisma (0.75 mm in-plane).

**Answer (all 1,356 pipelines / top 10 %):**
- Local vs bridge, same scanner: 8.2 % vs rescan floor 2.3 % (median a 0.99)
- Inter-scanner, same scanner pairs and runs (10 pairs, 4 subjects): bridge 4.6 vs local 6.0 % (bridge lower for 72 % of pipelines); top 10 %: 3.9 vs 7.5 % (95 %)
- Leave one subject out: without s002001, 8.0 vs 6.1 % (39 %); top 10 %: 6.4 vs 6.3 % (29 %). Dropping any other subject changes nothing
- Site 2 single-echo local is less repeatable: test-retest 2.7 vs 2.3 % bridge
- Calibration learned on the other subject (site5-prisma): 6.6 → 5.8 %, one training subject
- **New on v12.2:** the top 10 % by v12.2 simulation XSIM includes 30 pipelines (mostly PDF or LBV background removal) whose site 2 local deviates > 20 % from the bridge (local χ 1.3–2.2× bridge). With the v11 top-10 % set the numbers match v11 (3.6 vs 5.7 %; without s002001 5.8 vs 5.8 %)

**Interpretation:** no general bridge advantage: it comes from one subject with a single-echo local. Simulation XSIM alone no longer picks pipelines that are robust on single-echo data.

**Status:** done. The "good pipelines" definition (D9) needs revisiting: proposal 5.

**Figures:** `v12_bridge_vs_local_differing.png`, `protocol_overview.png`

**Speaker notes:**
This was the main analysis from last time. The local protocols that really differ from the bridge are the three site 2 single-echo protocols, the site 4 Skyra with 2 millimetre slices and the site 5 Prisma. Those locals differ from the bridge on the same scanner by about 8 percent against a rescan floor of 2. Between scanners, on the same pairs and runs, the bridge is better: 4.6 versus 6.0 percent across all pipelines. Leaving out subject s002001, the site 2 subject, the bridge is no longer better, and dropping any other subject changes nothing. So, as on v11, there is no general bridge advantage, only one subject with a single-echo local. One new thing: with the version 12.2 simulation scores, the top 10 percent now includes many PDF and LBV pipelines that score well in simulation but fail on the single-echo site 2 locals, by 20 percent or more. So simulation score alone isn't a safe definition of a good pipeline any more, and I'll propose a change.

---

## #15 Protocol overview for all 17 sessions

**Asked:** one view of every protocol, marking which locals count as "different" for #14 and why.

**Answer:**
- All bridges identical: 5 echoes, TE 5–29 ms, 1 mm isotropic, ~9 min
- Different (D8): site 2 ×3 (single echo, TE 17 ms, 0.8 mm), site4-skyra (1 × 1 × 2 mm), site5-prisma (0.75 mm in-plane, 8 echoes)
- Borderline (sensitivity only): site5-mr750 (8 echoes to 36 ms, 0.94 mm)
- Similar: site 1 (both scanners, same local protocol), site 3 ×2, site 6
- New since 10 Nov: the 8-echo Prisma locals (site 3, site 5) are bipolar readouts (echo spacing leaves 0.2 ms, no time for a monopolar flyback). Corrected before processing; effect on χ ≤ 3 %

**Status:** done. D8 to confirm with the group.

**Figure:** `protocol_overview.png`

**Speaker notes:**
Here is every protocol. The bridge is identical everywhere. The locals that count as different are the site 2 single-echo protocols, the site 4 Skyra with 2 millimetre slices and the site 5 Prisma at 0.75 millimetres in-plane; the site 5 MR750 is borderline and only used as a sensitivity check. One thing we found since last time: the eight-echo Prisma locals at sites 3 and 5 are bipolar. No header says so, but the echo spacing leaves only 0.2 milliseconds between readouts, too short for a monopolar flyback. They are now corrected like the site 3 MR750w. The effect on regional χ is at most 3 percent.

---

## For discussion: data sharing and hosting

Topics for the dataset owners and the group (no decisions yet):
1. **Scanner model next to site numbers:** public labels currently read "Site N · Vendor Model · 3 T". Keep, or reduce to vendor and field strength?
2. **Release of the EMTP data:** timeline and route (e.g. with the paper). Raw inputs stay private until then; derived results are public on QSM-CI
3. **Hosting:** OSF becomes read-only on 19 Feb 2027. Plan: move the private copy fully to a private Hugging Face dataset before then, OSF kept as a frozen copy. Is a different repository preferred for the release?
4. **Pilot dataset as example data:** a few pilot acquisitions are QSMxT's built-in example (and one is used by the browser version). Can these stay public? Who else needs to agree?
5. **Metadata:** identifying fields (institution name and address, station names, exam-card folder names) are stripped before anything becomes public. Any other fields to remove or keep?

**Speaker notes:**
These are questions about sharing the data that I'd like the group's view on. First, whether public labels can keep the scanner model next to the site number, or just vendor and field strength. Second, when and how the data becomes public; until then the raw inputs stay private and only derived results are on QSM-CI. Third, OSF goes read-only on the 19th of February, so the plan is to move the private copy to a private Hugging Face dataset before then, unless there's a preferred repository. Fourth, some pilot acquisitions are used as QSMxT's example data, and I'd like to confirm they can stay public. And fifth, which metadata to strip before release beyond institution, address, station and folder names.

---

## Proposals for decision (proposals, not decisions)

1. **New acquisitions, designed for calibration (#9, #12, #14):** at least 2 subjects on the same scanner pairs, so out-of-sample scanner-to-scanner calibration can be tested. In the same sessions: UK Biobank protocol, anisotropic single-echo SWI, 3D-EPI, a dummy GRE before bridge run 1 (or randomised order), and one repositioned bridge rescan. Account for the ~1-month gap. Basis: the bridge advantage rests on one subject (without s002001: 8.0 vs 6.1 %, bridge lower for 39 % of pipelines); only one scanner pair has 2 subjects; bridge run 1 still the noisy run (2.4 → 2.0 % without it)
2. **Fixed reference pipeline for the paper (#11):** QSMxT default (ROMEO + V-SHARP + iLSQR) on the next release (template mode, 0.5), with Laplacian + V-SHARP + iLSQR as a version-stable cross-check. Both pass visual QC. Basis: default chain about 1 point better at 0.5 than at v12.2's 4.4 %; Laplacian + V-SHARP + iLSQR 3.2 / 1.8 / 2.3 %. Alternative: ROMEO + PDF + MEDI (5.0 %)
3. **Final paper numbers on the next QSMxT release:** re-run the ROMEO-based cells (and the pilot) on the release with ROMEO 0.5 and bipolar support, then freeze. Alternative: freeze at v12.2 and footnote the ROMEO-affected chains
4. **Terminology and definitions:** confirm D5 (site = institution, comparisons per scanner) and D8 (which locals are "different")
5. **"Good pipelines" (D9):** add a robustness gate to the simulation ranking, e.g. drop pipelines with local-vs-bridge |a − 1| > 20 % on any scanner, or select on the v11 scores. Basis: 30 of the 55 v12.2 top-10 % pipelines fail on the site 2 single-echo locals

**Speaker notes:**
Five proposals for the group to decide. One: if we do ask for new scans, design them for calibration, with at least two subjects on the same scanner pairs, and add the UK Biobank, SWI and 3D-EPI protocols, a dummy scan before the first bridge run and a repositioned rescan in the same sessions. The bridge advantage rests on one subject, and we can't test scanner calibration with one subject per pair. Two: use the QSMxT default as the reference pipeline once the ROMEO fix is released, with Laplacian, V-SHARP and iLSQR as a cross-check that doesn't depend on the ROMEO setting. Three: take the paper's final numbers from the next release, re-running only the ROMEO-based cells, then freeze. Four: confirm the site terminology and the definition of different protocols. Five: the good-pipeline set needs a robustness check on top of the simulation score, because on the new scores more than half of it fails on the single-echo locals.

---

## Timeline: what's next and when

| When | What | Status |
|---|---|---|
| Done 25 Nov | v12.2 full re-run, bipolar Prisma locals corrected, pilot re-run, all follow-up analyses on v12.2 | done |
| Done 25 Nov | v12.2 results public on QSM-CI (QSM-CI#466, site-numbered IDs); pilot results with a ROMEO note | done; removal of the old-ID volume folders follows |
| From 1 Dec | Next QSMxT release prep: ROMEO 0.5 default, bipolar detection and correction, template mode + HARPERELLA investigation, parity on changed pipelines | in progress; release date not set (on Ashley's go) |
| Roughly early Dec | QSM-CI simulation scores for INR-QSM, MoDIP, χ-separation (running on a lent runner) | in progress |
| After the release | Re-run ROMEO-based cells on the release (if proposal 3 is agreed) | not scheduled |
| Not scheduled | Analysis repository on GitHub moved to v12.2; visual QC of v12.2 maps; UK Biobank conversion example (#6); head pose and raw-image checks for the October sessions | to be updated |
| Before 19 Feb 2027 | Private data copy off OSF to a private Hugging Face dataset | planned |

**Speaker notes:**
The v12.2 re-run is done and public on QSM-CI under the site-numbered IDs, with a note on the ROMEO issue, and every analysis here is on it. From the 1st of December I'm preparing the next QSMxT release with the ROMEO fix and bipolar support; there's no release date yet. The simulation scores for the last few methods should come in around early December. If we agree on final numbers from the next release, the ROMEO cells get re-run after it. Updating the repository on GitHub, QC of the new maps and the UK Biobank example aren't scheduled yet. And the private data copy has to leave OSF before the 19th of February.
