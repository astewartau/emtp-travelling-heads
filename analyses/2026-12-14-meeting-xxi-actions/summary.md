# Meeting XXI actions (2) and (3): summary for Simon and Ferdinand

Draft email text (14 Dec 2026). site-numbered IDs only. Numbers from the simulated-protocols plan (§8–9), the 6 Dec mask-fix rerun, and `v3_fixed.md` here.

Dear Simon and Ferdinand,

Here are the results of the two checks we agreed at meeting XXI. All numbers are regional slopes between two maps, given as the median |a − 1| in percent, as in the 30 Nov slides. The bridge test-retest floor is about 2 %.

**Single echo (Subject 2, TE 17 ms).** I took echo 3 (TE 17 ms) of s002001's 5-echo bridge on each of the three Site 2 scanners and reconstructed it as a single-echo scan at 1 mm. Against the real single-echo local on the same scanners, it reproduces part of the local's difference from the bridge. Over the 61 pipelines, the simulated single echo differs from the bridge by 3.6 % and the real local by 8.3 %. For the QSMxT default (ROMEO, V-SHARP, iLSQR) the two values are 4.0 % and 1.1 %. Echo count explains most of the large deviations of the PDF chains, STAR-QSM and the UK Biobank pipeline. It does not explain those of MEDI or QSMART. When the real local was reduced to 1 mm in k-space (19 pipelines), its difference from the bridge fell from 8.3 to 4.8 %. So a good part of the Site 2 effect comes from the 0.8 mm voxels and the different sequence (TR, flip angle, bandwidth), which the bridge data cannot simulate.

An earlier version of these results showed a large deficit for ROMEO-based pipelines on the simulated single echo. That turned out to be a masking step in our benchmark pipeline: Siemens phase has a few voxels at exactly 0 rad, and single-echo field maps were masked out there. This has been fixed and rerun, and the numbers here are after the fix.

**Anisotropic slices (2 mm).** At the meeting we discussed averaging slice pairs. I tested that against the real 2 mm local on the Site 4 Skyra (s004001, 3 runs), together with keeping only the central half of k-space along the slice direction. Slice-pair averaging matched the real 2 mm images less well (magnitude correlation at the last echo 0.84, against 0.89 for the k-space version with the local's partial Fourier; real run-to-run 0.93). The 2 mm slab is 3D encoded, so its slice profile follows k-space truncation, while averaging gives a box profile. I therefore used k-space truncation. On regional χ it matched the real local to 2.1 %, the same as the local's own test-retest (2.2 %), and it reproduced most of the real local's difference from the bridge (3.9 % against 6.5 %; QSMxT default 8.4 % against 9.9 %).

**All subjects.** I then applied both simulations, plus a dual-echo and a UK Biobank-like version, to all 51 bridge scans (6 subjects, 11 scanners, 3 runs) and ran 61 pipelines. Between scanners, the bridge agrees better than a single-echo or thick-slice protocol, in most pipelines and in every leave-one-subject-out fold:

| Simulated protocol | Between scanners, bridge | Between scanners, simulated | Pipelines where bridge is better (leave-one-subject-out range) |
|---|---|---|---|
| Single echo, TE 17 ms, 1 mm | 4.6 % | 5.1 % | 69 % (61–85 %) |
| 2 mm slices, 5 echoes | 4.6 % | 6.5 % | 70 % (66–72 %) |
| 3 mm slices, 2 echoes (UK Biobank-like) | 4.6 % | 8.0 % | 75 % (70–82 %) |
| 2 echoes (11 and 23 ms), 1 mm | 4.6 % | 4.4 % | 43 % (33–57 %) |

So the bridge's advantage over the single-echo locals does not rest on Subject 2 alone, though it is smaller for single echo than our first numbers suggested. Two echoes at 1 mm cost almost nothing.

**Caveats.**
- Each validation uses one subject: s004001 for 2 mm and s002001 for single echo.
- The simulated 2 mm images are 10–14 % sharper at edges than the scanner's 2 mm reconstruction, so the simulation likely understates the 2 mm effect. The all-subject 2 mm run did not include partial Fourier.
- The simulated single echo keeps the bridge's bandwidth, TR, flip angle and 1 mm voxels, so it isolates echo count only.
- Simulated scans are compared with bridges from other runs; the real locals with the adjacent bridge.
- 2D multi-slice, 3D-EPI, acceleration and coil combination cannot be simulated from these data. Raw k-space or per-coil images in any new acquisitions would make that possible.
- These results are unpublished and the masking fix is not yet merged.

Best wishes,
Ashley
