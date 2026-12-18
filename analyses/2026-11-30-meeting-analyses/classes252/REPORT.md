# EMTP: bridge vs local on the differing locals, corrected classes (decision 252, 1 Dec 2026)

Same data (v12.2 final pair fits), pipeline sets (all 543, good 55, toolbox-6) and definitions as goodalgo/ (per pipeline median over pairs, then median over pipelines; inter-scanner matched on scanner pair, subject, runs). Only change: site5-mr750 moves from borderline to different. Different = site2-skyra, site2-prisma, site2-cimax, site4-skyra, site5-prisma, site5-mr750; similar = site1-achieva, site1-elition, site3-mr750w, site3-prisma, site6-ingenia. Old classes reproduce goodalgo's numbers exactly (asserted in run252.py).

Cells: bridge / local median |a − 1| (%), % of pipelines with bridge better.

## Local vs bridge, same scanner, differing locals
| | old | new |
|---|---|---|
| all 543 | 8.9 (floor 2.2) | 6.8 (floor 2.1) |
| good 55 | 6.7 (2.0) | 6.1 (1.9) |
| toolbox-6 | 5.8 (2.1) | 4.9 (1.9) |

## Inter-scanner, matched, differing locals
| | old (10 pairs, 4 subj) | new (12 pairs, 4 subj) |
|---|---|---|
| all 543 | 4.2 / 6.2, 78 % | 4.6 / 6.5, 75 % |
| good 55 | 3.8 / 5.3, 85 % | 3.9 / 5.6, 82 % |
| toolbox-6 | 5.1 / 4.6, 67 % | 5.3 / 5.1, 50 % |
New pairs: site1-achieva|site5-mr750 (s005002), site1-elition|site5-mr750 (s005001).

## Leave one subject out (all 543 / good 55, new)
| left out | all | good |
|---|---|---|
| none | 4.6/6.5, 75 % | 3.9/5.6, 82 % |
| s002001 | 7.4/7.7, 46 % | 6.4/6.1, 56 % |
| s004001 | 4.4/6.4, 76 % | 3.8/5.8, 78 % |
| s005001 | 4.2/6.4, 76 % | 3.7/5.6, 80 % |
| s005002 | 4.1/6.3, 79 % | 3.7/5.7, 84 % |
(old: without s002001 7.4/7.5, 49 % all; 6.0/6.3, 45 % good)

## By type (new)
| type | set | local vs bridge (floor) | inter-scanner |
|---|---|---|---|
| single echo (site 2 ×3; s002001; 6 pairs) | all / good | 9.9 (2.3) / 8.3 (2.2) | 3.2/6.8, 83 % / 2.7/6.0, 85 % |
| 2 mm slices (site4-skyra, site5-prisma, site5-mr750; 3 subj; 6 pairs) | all / good | 6.4 (2.1) / 4.4 (1.8) | 7.4/7.7, 46 % / 6.4/6.1, 56 % |
| similar (2 subj; 4 pairs) | all / good | 3.3 (1.8) / 2.9 (1.8) | 5.6/5.7, 50 % / 7.1/9.5, 47 % |

## Conclusion
Unchanged: no general bridge advantage; it rests on s002001 (single echo). The 2 mm-slice group (3 subjects) is even between scanners (46 % / 56 %), although those locals differ from the bridge on the same scanner by ~3× the rescan floor.

Files: run252.py(.log), numbers_new.json, numbers_old_recomputed.json, protocol_types.json, numbers.json, analyse.py (switchable classes), figs252.py → figs/loso_differing.png, figs/protocol_types.png.
