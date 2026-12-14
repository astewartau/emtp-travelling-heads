## Toolbox pipelines as an alternative to the "good pipelines"

**Asked (30 Nov):** can the toolbox pipelines shipped in QSMxT v12 (MEDI toolbox, STI Suite, QSMART, HEIDI, UK Biobank) stand in for the good pipelines (top 10 % by simulation XSIM)?

**Done:** no new runs. Each toolbox pipeline that gives a total χ map has a matching chain among the 1,356 pipelines, so the existing results were reused. None of the 6 is in the good set. χ-separation and DECOMPOSE give separated maps (paramagnetic and diamagnetic), so they are not in this comparison.

**Answer (median |a − 1|; toolbox set of 6 / incl. variants (10) / good pipelines (54) / all 1,356):**

| | Toolbox (6) | Toolbox (10) | Good (54) | All |
|---|---|---|---|---|
| Inter-scanner, all pairs | 4.2 % | 4.5 % | 5.0 % | 5.3 % |
| Inter-scanner, bridge / local | 4.8 / 4.9 % | 5.4 / 6.2 % | 4.3 / 6.0 % | 5.1 / 5.8 % |
| Test-retest, bridge / local | 1.9 / 1.8 % | 1.9 / 1.8 % | 2.2 / 1.7 % | 2.4 / 1.8 % |
| Test-retest without run 1, bridge / local | 1.7 / 1.6 % | 1.7 / 1.6 % | 1.7 / 1.8 % | 2.0 / 1.9 % |
| Local vs bridge | 3.3 % | 4.3 % | 3.8 % | 4.9 % |

- Per pipeline, inter-scanner bridge / local: STI Suite STAR-QSM 2.5 / 2.8, STI Suite iLSQR 3.1 / 2.8, HEIDI 5.4 / 2.2, UK Biobank 4.1 / 7.0, MEDI toolbox 6.9 / 8.3, QSMART 10.8 / 12.2 %
- #14, same scanner pairs and runs on the differing locals: bridge 5.1 vs local 4.6 % (bridge lower for 4 of 6 pipelines); without s002001 7.4 vs 6.2 %. Good pipelines: 3.6 vs 5.7 %; without s002001 5.8 vs 5.8 %
- Site 2 single-echo locals: no toolbox pipeline reads > 20 % high (good pipelines: 16 of 54). Local vs bridge on the differing locals 5.8 % (good 6.7 %, rescan floor 2.0–2.1 %)
- Vendor, bridge / local: Siemens vs Siemens, same site 2.4 / 2.9 %; Philips vs Siemens 5.2 / 5.4 %; GE vs Philips 5.6 / 5.1 %; GE vs Siemens, same site 5.4 / 6.1 %; Philips vs Philips 3.0 / 6.2 %
- #6 conversion, SD across the 6 toolbox pipelines (pallidum / caudate, ppb): none 29.1 / 15.7; one factor per pipeline 8.1 / 4.3; learned on reference bridge 12.0 / 3.9; scanner level 3.7 / 1.5; rescan 1.5 / 0.7

**Interpretation:** the toolbox pipelines reproduce as well as the good pipelines (inter-scanner 4.2 vs 5.0 %, test-retest about 2 %), and none of them fails on the site 2 single-echo locals. The conclusions stay the same with either set. The bridge advantage on differing locals rests on s002001 in both sets (toolbox: none even with it). Conversion does not reach the scanner level. The two STI Suite pipelines are the most reproducible (inter-scanner 2.5–3.1 %). QSMART is the least (10.8–12.2 %).

Caveats: all pipelines run on the shared HD-BET mask, not each toolbox's own. HEIDI uses QSMxT's ROMEO + V-SHARP upstream, and UK Biobank is UK Biobank's original pipeline. A set of 6 is small: QSMART moves its median.

**Status:** done 30 Nov from the v12.2 results (no new runs). χ-separation and DECOMPOSE toolbox pipelines: not compared (separated maps, not total χ).

**Figure:** `toolbox_set.png`

**Speaker notes:**
Today I asked whether the toolbox pipelines in QSMxT could replace the good-pipeline set. These are the MEDI toolbox, STI Suite with iLSQR or STAR-QSM, QSMART, HEIDI and the UK Biobank pipeline. They are the whole pipelines the original toolboxes run. All six are already among the 1,356 pipelines, so no new reconstructions were needed. Between scanners the six agree to 4.2 percent, against 5.0 for the good pipelines and 5.3 for all of them, and rescans agree to about 2 percent in every set. On the bridge they are slightly worse than the good set, 4.8 against 4.3, and on the local protocols better, 4.9 against 6.0. Unlike 16 of the good pipelines, none of them reads more than 20 percent high on the site 2 single-echo locals. Within the six, the two STI Suite pipelines are the most reproducible, at about 3 percent, and QSMART the least, at 11 to 12. With only six pipelines, that one moves the median, and adding the four parity variants takes inter-scanner to 4.5 percent. The main conclusions don't change. The bridge advantage on the differing locals comes from one subject, and here it isn't there even with that subject. Converting between pipelines still doesn't get to the scanner level. One caveat is that all pipelines use the same brain mask rather than each toolbox's own.
