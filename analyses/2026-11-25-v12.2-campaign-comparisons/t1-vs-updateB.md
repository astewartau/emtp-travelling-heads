# EMTP v12.2 (tranche) vs update B (`fde3619`)

Pipelines: update B 1356, v12.2 130, in both 130. Acquisitions: 102 → 102.

## Summary

- **inter-scanner** (130 shared pipelines, median 306 shared pairs each): median |a−1| 5.6% → 5.4%; 41 better, 26 worse by more than 0.5 points, 63 about the same
  - methods that moved most (median over their pipelines):
    - bfr `lbv-qsmrs` (18 pipelines): 8.7% → 6.0%
    - bfr `pdf-qsmrs` (18 pipelines): 7.8% → 6.5%
    - dipole `whqsm-qsmrs` (14 pipelines): 8.7% → 7.3%
    - bfr `ismv-qsmrs` (18 pipelines): 6.8% → 5.8%
    - dipole `whqsm-qsmrs.flatinmask` (14 pipelines): 6.9% → 6.1%
    - dipole `fansi-nltv-qsmrs` (14 pipelines): 6.5% → 5.8%
  - biggest single-pipeline shifts:
    - `laplacian-qsmrs+pdf-qsmrs+whqsm-qsmrs`: 25.0% → 5.0%
    - `laplacian-qsmrs+pdf-qsmrs+l1qsm-qsmrs`: 22.0% → 5.3%
    - `laplacian-qsmrs+pdf-qsmrs+fansi-nltv-qsmrs`: 20.4% → 6.4%
    - `laplacian-qsmrs+pdf-qsmrs+hdqsm-qsmrs`: 19.6% → 6.2%
    - `laplacian-qsmrs+pdf-qsmrs+whqsm-qsmrs.flatinmask`: 17.1% → 6.3%
- **test-retest** (130 shared pipelines, median 102 shared pairs each): median |a−1| 2.0% → 2.1%; 1 better, 21 worse by more than 0.5 points, 108 about the same
  - methods that moved most (median over their pipelines):
    - bfr `lbv-qsmrs` (18 pipelines): 1.8% → 2.4%
- **vs bridge** (130 shared pipelines, median 51 shared pairs each): median |a−1| 4.3% → 4.4%; 36 better, 30 worse by more than 0.5 points, 64 about the same
  - methods that moved most (median over their pipelines):
    - dipole `whqsm-qsmrs` (14 pipelines): 10.5% → 9.3%
    - bfr `iharperella-qsmrs` (18 pipelines): 6.2% → 5.4%
    - bfr `ismv-qsmrs` (18 pipelines): 3.8% → 4.4%
    - bfr `lbv-qsmrs` (18 pipelines): 6.0% → 6.6%
    - dipole `amp-pe-qsmrs` (14 pipelines): 3.4% → 3.9%
  - biggest single-pipeline shifts:
    - `laplacian-qsmrs+ismv-qsmrs+whqsm-qsmrs`: 21.1% → 8.6%
    - `laplacian-qsmrs+pdf-qsmrs+fansi-nltgv-qsmrs`: 11.2% → 5.0%
    - `laplacian-qsmrs+lbv-qsmrs+l1qsm-qsmrs`: 2.1% → 8.0%
    - `laplacian-qsmrs+lbv-qsmrs+whqsm-qsmrs`: 19.8% → 14.2%
    - `laplacian-qsmrs+iharperella-qsmrs+whqsm-qsmrs`: 20.1% → 15.2%

## Per pipeline: median |a−1| (update B → v12.2), shared pairs only

| pipeline | inter-scanner | test-retest | vs bridge |
|---|---|---|---|
| `laplacian-qsmrs.sti+vsharp-qsmrs+ilsqr-qsmrs` | 2.9% → 2.9% | 1.6% → 1.6% | 2.5% → 2.5% |
| `laplacian-qsmrs+vsharp-qsmrs+whqsm-qsmrs.flatinmask` | 3.1% → 3.1% | 1.5% → 1.8% | 3.0% → 3.1% |
| `laplacian-qsmrs+resharp-qsmrs+whqsm-qsmrs.flatinmask` | 2.8% → 3.2% | 1.5% → 1.9% | 4.9% → 5.6% |
| `laplacian-qsmrs+vsharp-qsmrs+ilsqr-qsmrs` | 3.1% → 3.2% | 1.6% → 1.8% | 2.8% → 2.8% |
| `laplacian-qsmrs+resharp-qsmrs+l1qsm-qsmrs` | 3.7% → 3.3% | 1.6% → 2.0% | 3.3% → 2.8% |
| `laplacian-qsmrs+iharperella-qsmrs.wholerim+ilsqr-qsmrs` | 3.8% → 3.4% | 2.2% → 1.9% | 2.8% → 3.0% |
| `laplacian-qsmrs+vsharp-qsmrs+l1qsm-qsmrs` | 3.1% → 3.4% | 2.0% → 1.9% | 3.1% → 2.8% |
| `romeo-qsmrs+vsharp-qsmrs+amp-pe-qsmrs` | 3.6% → 3.5% | 1.9% → 1.8% | 2.7% → 2.9% |
| `laplacian-qsmrs+vsharp-qsmrs+amp-pe-qsmrs` | 3.2% → 3.5% | 1.9% → 1.8% | 2.8% → 3.1% |
| `laplacian-qsmrs+vsharp-qsmrs+medi-qsmrs` | 3.5% → 3.6% | 1.8% → 1.9% | 2.4% → 2.6% |
| `laplacian-qsmrs+resharp-qsmrs+amp-pe-qsmrs` | 4.1% → 3.6% | 1.5% → 2.0% | 2.6% → 2.6% |
| `laplacian-qsmrs+resharp-qsmrs+fansi-nltgv-qsmrs` | 4.6% → 3.6% | 1.8% → 2.1% | 2.5% → 2.9% |
| `laplacian-qsmrs+iharperella-qsmrs.wholerim+l1qsm-qsmrs` | 5.1% → 3.8% | 2.1% → 2.2% | 4.4% → 3.9% |
| `romeo-qsmrs+resharp-qsmrs+l1qsm-qsmrs` | 4.0% → 3.8% | 2.2% → 2.1% | 3.0% → 3.2% |
| `romeo-qsmrs+iharperella-qsmrs.wholerim+ilsqr-qsmrs` | 3.8% → 3.9% | 2.3% → 2.7% | 3.1% → 3.1% |
| `laplacian-qsmrs+resharp-qsmrs+ilsqr-qsmrs` | 3.8% → 4.0% | 1.6% → 2.0% | 2.5% → 2.7% |
| `romeo-qsmrs+resharp-qsmrs+amp-pe-qsmrs` | 4.2% → 4.1% | 2.0% → 2.1% | 3.2% → 2.9% |
| `romeo-qsmrs+resharp-qsmrs+fansi-nltgv-qsmrs` | 4.5% → 4.1% | 2.1% → 1.9% | 3.9% → 4.0% |
| `laplacian-qsmrs+ismv-qsmrs+ilsqr-qsmrs` | 8.0% → 4.1% | 1.5% → 1.8% | 2.2% → 4.8% |
| `romeo-qsmrs+vsharp-qsmrs+medi-qsmrs` | 3.6% → 4.2% | 1.9% → 2.2% | 2.9% → 3.5% |
| `laplacian-qsmrs+resharp-qsmrs+fansi-nltv-qsmrs` | 4.5% → 4.3% | 1.6% → 2.1% | 3.7% → 3.6% |
| `romeo-qsmrs+vsharp-qsmrs+l1qsm-qsmrs` | 4.2% → 4.3% | 2.0% → 2.0% | 2.7% → 2.4% |
| `laplacian-qsmrs+iharperella-qsmrs.wholerim+amp-pe-qsmrs` | 3.7% → 4.3% | 1.9% → 1.9% | 2.7% → 3.6% |
| `laplacian-qsmrs+vsharp-qsmrs+fansi-nltgv-qsmrs` | 3.9% → 4.3% | 1.7% → 1.7% | 3.1% → 3.2% |
| `romeo-qsmrs+ismv-qsmrs+ilsqr-qsmrs` | 4.0% → 4.4% | 2.1% → 2.0% | 4.0% → 4.0% |
| `laplacian-qsmrs+iharperella-qsmrs.wholerim+hdqsm-qsmrs` | 4.5% → 4.4% | 2.2% → 2.1% | 4.2% → 5.4% |
| `laplacian-qsmrs+ismv-qsmrs+whqsm-qsmrs.flatinmask` | 9.4% → 4.4% | 1.3% → 1.7% | 9.2% → 6.2% |
| `romeo-qsmrs+vsharp-qsmrs+ilsqr-qsmrs` | 3.5% → 4.5% | 1.6% → 1.4% | 2.5% → 2.5% |
| `romeo-qsmrs+resharp-qsmrs+fansi-nltv-qsmrs` | 4.9% → 4.6% | 2.0% → 2.1% | 3.9% → 4.5% |
| `laplacian-qsmrs+iharperella-qsmrs+ilsqr-qsmrs` | 4.5% → 4.6% | 2.3% → 2.9% | 2.9% → 3.0% |
| `laplacian-qsmrs+ismv-qsmrs+l1qsm-qsmrs` | 7.2% → 4.6% | 1.3% → 1.9% | 2.9% → 4.4% |
| `romeo-qsmrs+lbv-qsmrs+medi-qsmrs` | 4.2% → 4.6% | 1.6% → 1.7% | 2.5% → 2.3% |
| `romeo-qsmrs+iharperella-qsmrs.wholerim+hdqsm-qsmrs` | 4.8% → 4.6% | 2.1% → 2.5% | 6.2% → 5.4% |
| `laplacian-qsmrs+vsharp-qsmrs+whqsm-qsmrs` | 4.5% → 4.6% | 2.0% → 1.8% | 5.5% → 5.3% |
| `romeo-qsmrs+vsharp-qsmrs+fansi-nltv-qsmrs` | 4.9% → 4.6% | 1.8% → 1.9% | 3.4% → 4.2% |
| `romeo-qsmrs+vsharp-qsmrs+fansi-nltgv-qsmrs` | 5.0% → 4.7% | 1.8% → 1.8% | 3.2% → 4.0% |
| `laplacian-qsmrs+lbv-qsmrs+medi-qsmrs` | 4.4% → 4.7% | 1.6% → 1.7% | 3.7% → 2.8% |
| `romeo-qsmrs+resharp-qsmrs+whqsm-qsmrs.flatinmask` | 3.8% → 4.7% | 2.1% → 2.0% | 6.0% → 6.0% |
| `laplacian-qsmrs+vsharp-qsmrs+fansi-nltv-qsmrs` | 4.1% → 4.7% | 1.7% → 1.9% | 3.5% → 3.7% |
| `romeo-qsmrs+vsharp-qsmrs+whqsm-qsmrs.flatinmask` | 3.7% → 4.8% | 1.9% → 1.7% | 3.3% → 3.4% |
| `romeo-qsmrs+vsharp-qsmrs+hdqsm-qsmrs` | 4.9% → 4.8% | 1.8% → 1.8% | 4.0% → 4.1% |
| `romeo-qsmrs+ismv-qsmrs+l1qsm-qsmrs` | 5.0% → 4.9% | 1.9% → 1.9% | 4.7% → 5.4% |
| `laplacian-qsmrs+ismv-qsmrs+amp-pe-qsmrs` | 10.3% → 4.9% | 1.2% → 1.8% | 3.5% → 3.2% |
| `romeo-qsmrs+iharperella-qsmrs.wholerim+amp-pe-qsmrs` | 5.2% → 4.9% | 2.3% → 2.6% | 3.6% → 4.1% |
| `laplacian-qsmrs+pdf-qsmrs+medi-qsmrs` | 4.6% → 5.0% | 1.7% → 1.9% | 3.2% → 3.3% |
| `romeo-qsmrs+iharperella-qsmrs+ilsqr-qsmrs` | 4.9% → 5.0% | 2.7% → 3.2% | 4.9% → 5.2% |
| `romeo-qsmrs+lbv-qsmrs+ilsqr-qsmrs` | 5.5% → 5.0% | 1.9% → 2.3% | 5.1% → 5.5% |
| `laplacian-qsmrs+iharperella-qsmrs+medi-qsmrs` | 4.8% → 5.0% | 1.7% → 1.8% | 4.0% → 3.5% |
| `laplacian-qsmrs+pdf-qsmrs+whqsm-qsmrs` | 25.0% → 5.0% | 2.1% → 2.3% | 13.4% → 8.7% |
| `romeo-qsmrs+iharperella-qsmrs+medi-qsmrs` | 4.5% → 5.1% | 1.6% → 1.9% | 2.6% → 3.4% |
| `laplacian-qsmrs+iharperella-qsmrs.wholerim+medi-qsmrs` | 4.8% → 5.1% | 1.6% → 1.7% | 3.9% → 3.3% |
| `laplacian-qsmrs+vsharp-qsmrs+hdqsm-qsmrs` | 5.0% → 5.1% | 1.9% → 1.8% | 4.6% → 3.9% |
| `romeo-qsmrs+iharperella-qsmrs.wholerim+medi-qsmrs` | 4.6% → 5.1% | 1.6% → 1.9% | 2.8% → 3.3% |
| `romeo-qsmrs+resharp-qsmrs+ilsqr-qsmrs` | 4.3% → 5.1% | 1.8% → 1.9% | 2.6% → 2.7% |
| `romeo-qsmrs+iharperella-qsmrs.wholerim+fansi-nltgv-qsmrs` | 6.5% → 5.1% | 2.5% → 2.9% | 3.8% → 4.3% |
| `laplacian-qsmrs+iharperella-qsmrs.wholerim+fansi-nltgv-qsmrs` | 6.2% → 5.2% | 2.4% → 2.0% | 4.4% → 3.7% |
| `ukb-qsm` | 5.2% → 5.2% | 1.9% → 1.9% | 2.8% → 2.9% |
| `romeo-qsmrs+resharp-qsmrs+medi-qsmrs` | 4.9% → 5.2% | 1.7% → 1.8% | 4.0% → 3.7% |
| `romeo-qsmrs+ismv-qsmrs+amp-pe-qsmrs` | 5.2% → 5.2% | 1.7% → 1.7% | 2.8% → 3.5% |
| `romeo-qsmrs+pdf-qsmrs+medi-qsmrs` | 4.6% → 5.3% | 1.7% → 2.0% | 3.1% → 2.9% |
| `laplacian-qsmrs+iharperella-qsmrs.wholerim+fansi-nltv-qsmrs` | 6.1% → 5.3% | 2.2% → 2.1% | 5.4% → 3.6% |
| `laplacian-qsmrs+resharp-qsmrs+hdqsm-qsmrs` | 4.9% → 5.3% | 1.8% → 2.1% | 5.2% → 5.3% |
| `romeo-qsmrs+vsharp-qsmrs+whqsm-qsmrs` | 4.8% → 5.3% | 1.9% → 2.1% | 4.2% → 4.4% |
| `laplacian-qsmrs+pdf-qsmrs+l1qsm-qsmrs` | 22.0% → 5.3% | 2.0% → 2.3% | 8.8% → 6.8% |
| `romeo-qsmrs+lbv-qsmrs+hdqsm-qsmrs` | 5.5% → 5.4% | 2.7% → 2.6% | 7.4% → 7.1% |
| `romeo-qsmrs+resharp-qsmrs+hdqsm-qsmrs` | 5.6% → 5.4% | 2.1% → 2.0% | 5.2% → 5.6% |
| `laplacian-qsmrs+ismv-qsmrs+hdqsm-qsmrs` | 9.7% → 5.4% | 1.1% → 2.1% | 3.6% → 3.7% |
| `laplacian-qsmrs+tfi-qsmrs` | 8.7% → 5.4% | 1.6% → 2.0% | 3.9% → 3.6% |
| `laplacian-qsmrs+lbv-qsmrs+ilsqr-qsmrs` | 12.0% → 5.5% | 1.5% → 2.2% | 3.4% → 4.7% |
| `romeo-qsmrs+resharp-qsmrs+whqsm-qsmrs` | 5.7% → 5.5% | 2.3% → 2.3% | 7.2% → 6.1% |
| `laplacian-qsmrs+iharperella-qsmrs+fansi-nltv-qsmrs` | 5.9% → 5.6% | 2.8% → 2.4% | 4.9% → 3.5% |
| `laplacian-qsmrs+pdf-qsmrs+ilsqr-qsmrs` | 15.8% → 5.6% | 2.3% → 2.0% | 3.7% → 4.1% |
| `laplacian-qsmrs+resharp-qsmrs+medi-qsmrs` | 4.7% → 5.7% | 1.6% → 1.5% | 3.6% → 4.0% |
| `romeo-qsmrs+iharperella-qsmrs.wholerim+fansi-nltv-qsmrs` | 6.8% → 5.8% | 2.1% → 2.7% | 4.9% → 4.8% |
| `laplacian-qsmrs+lbv-qsmrs+l1qsm-qsmrs` | 12.2% → 5.8% | 1.4% → 2.5% | 2.1% → 8.0% |
| `laplacian-qsmrs+pdf-qsmrs+amp-pe-qsmrs` | 11.5% → 5.8% | 2.2% → 2.1% | 4.4% → 4.3% |
| `laplacian-qsmrs+lbv-qsmrs+hdqsm-qsmrs` | 10.9% → 5.8% | 1.4% → 2.6% | 4.9% → 7.4% |
| `romeo-qsmrs+ismv-qsmrs+hdqsm-qsmrs` | 6.0% → 5.8% | 2.1% → 2.1% | 4.3% → 4.4% |
| `laplacian-qsmrs+lbv-qsmrs+amp-pe-qsmrs` | 12.8% → 5.8% | 1.5% → 2.3% | 2.6% → 7.4% |
| `romeo-qsmrs+iharperella-qsmrs.wholerim+l1qsm-qsmrs` | 5.4% → 5.8% | 2.3% → 3.0% | 6.0% → 5.6% |
| `romeo-qsmrs+lbv-qsmrs+whqsm-qsmrs.flatinmask` | 6.7% → 5.8% | 2.1% → 2.3% | 6.4% → 6.4% |
| `laplacian-qsmrs+iharperella-qsmrs+l1qsm-qsmrs` | 6.1% → 5.9% | 2.8% → 2.7% | 6.2% → 4.0% |
| `romeo-qsmrs+ismv-qsmrs+fansi-nltv-qsmrs` | 5.9% → 5.9% | 2.0% → 2.0% | 3.5% → 4.3% |
| `laplacian-qsmrs+ismv-qsmrs+fansi-nltgv-qsmrs` | 8.4% → 5.9% | 1.4% → 2.1% | 3.4% → 2.9% |
| `laplacian-qsmrs+resharp-qsmrs+whqsm-qsmrs` | 4.7% → 5.9% | 1.9% → 2.1% | 8.2% → 7.5% |
| `romeo-qsmrs+tfi-qsmrs` | 6.2% → 5.9% | 2.2% → 2.1% | 3.1% → 3.2% |
| `laplacian-qsmrs+iharperella-qsmrs+hdqsm-qsmrs` | 4.4% → 6.0% | 2.6% → 2.3% | 5.4% → 4.8% |
| `laplacian-qsmrs+iharperella-qsmrs+whqsm-qsmrs.flatinmask` | 6.7% → 6.0% | 2.4% → 2.2% | 11.0% → 9.9% |
| `laplacian-qsmrs+ismv-qsmrs+fansi-nltv-qsmrs` | 7.4% → 6.1% | 1.3% → 1.9% | 3.1% → 3.6% |
| `laplacian-qsmrs+iharperella-qsmrs.wholerim+whqsm-qsmrs.flatinmask` | 7.0% → 6.1% | 2.1% → 1.8% | 6.0% → 7.0% |
| `laplacian-qsmrs+iharperella-qsmrs+fansi-nltgv-qsmrs` | 5.3% → 6.1% | 2.5% → 2.2% | 5.6% → 5.0% |
| `romeo-qsmrs+lbv-qsmrs+l1qsm-qsmrs` | 6.1% → 6.1% | 2.3% → 2.4% | 6.6% → 5.4% |
| `laplacian-qsmrs+ismv-qsmrs+medi-qsmrs` | 5.5% → 6.1% | 2.4% → 2.2% | 4.0% → 4.4% |
| `romeo-qsmrs+ismv-qsmrs+medi-qsmrs` | 6.4% → 6.2% | 2.5% → 2.5% | 4.4% → 4.5% |
| `laplacian-qsmrs+pdf-qsmrs+hdqsm-qsmrs` | 19.6% → 6.2% | 2.0% → 2.5% | 5.4% → 6.3% |
| `laplacian-qsmrs+pdf-qsmrs+whqsm-qsmrs.flatinmask` | 17.1% → 6.3% | 1.6% → 1.9% | 5.9% → 5.5% |
| `romeo-qsmrs+ismv-qsmrs+whqsm-qsmrs.flatinmask` | 5.5% → 6.4% | 2.0% → 2.0% | 5.9% → 5.0% |
| `laplacian-qsmrs+pdf-qsmrs+fansi-nltv-qsmrs` | 20.4% → 6.4% | 2.2% → 2.3% | 9.8% → 6.5% |
| `romeo-qsmrs+ismv-qsmrs+fansi-nltgv-qsmrs` | 6.3% → 6.5% | 2.1% → 2.1% | 3.1% → 3.5% |
| `laplacian-qsmrs+ismv-qsmrs+whqsm-qsmrs` | 13.9% → 6.5% | 1.6% → 1.9% | 21.1% → 8.6% |
| `romeo-qsmrs+pdf-qsmrs+hdqsm-qsmrs` | 6.9% → 6.6% | 2.6% → 2.6% | 6.4% → 6.7% |
| `laplacian-qsmrs+lbv-qsmrs+whqsm-qsmrs.flatinmask` | 13.8% → 6.6% | 1.3% → 2.0% | 9.6% → 5.4% |
| `laplacian-qsmrs+iharperella-qsmrs+amp-pe-qsmrs` | 4.9% → 6.6% | 2.4% → 2.7% | 3.9% → 4.7% |
| `romeo-qsmrs+lbv-qsmrs+amp-pe-qsmrs` | 6.6% → 6.7% | 2.2% → 2.1% | 8.1% → 7.6% |
| `romeo-qsmrs+iharperella-qsmrs+amp-pe-qsmrs` | 7.0% → 6.7% | 3.1% → 3.2% | 6.4% → 5.7% |
| `laplacian-qsmrs+lbv-qsmrs+whqsm-qsmrs` | 16.0% → 6.8% | 2.1% → 2.6% | 19.8% → 14.2% |
| `laplacian-qsmrs+pdf-qsmrs+fansi-nltgv-qsmrs` | 17.3% → 6.9% | 2.1% → 2.4% | 11.2% → 5.0% |
| `romeo-qsmrs+lbv-qsmrs+fansi-nltv-qsmrs` | 7.3% → 7.1% | 2.2% → 2.4% | 5.7% → 4.9% |
| `romeo-qsmrs+iharperella-qsmrs+l1qsm-qsmrs` | 7.8% → 7.1% | 4.5% → 4.3% | 6.1% → 8.3% |
| `romeo-qsmrs+iharperella-qsmrs+hdqsm-qsmrs` | 6.9% → 7.2% | 4.1% → 3.8% | 8.2% → 7.5% |
| `romeo-qsmrs+pdf-qsmrs+amp-pe-qsmrs` | 7.5% → 7.2% | 2.2% → 2.2% | 5.0% → 4.2% |
| `romeo-qsmrs+pdf-qsmrs+l1qsm-qsmrs` | 7.3% → 7.4% | 2.2% → 2.2% | 7.1% → 6.6% |
| `laplacian-qsmrs+lbv-qsmrs+fansi-nltv-qsmrs` | 11.2% → 7.6% | 1.6% → 2.1% | 3.5% → 7.7% |
| `romeo-qsmrs+lbv-qsmrs+fansi-nltgv-qsmrs` | 8.6% → 7.7% | 2.5% → 2.6% | 8.0% → 5.6% |
| `romeo-qsmrs+lbv-qsmrs+whqsm-qsmrs` | 8.7% → 7.9% | 2.3% → 2.4% | 10.4% → 10.7% |
| `romeo-qsmrs+pdf-qsmrs+whqsm-qsmrs` | 6.8% → 8.0% | 2.4% → 2.6% | 10.6% → 9.8% |
| `romeo-qsmrs+pdf-qsmrs+fansi-nltv-qsmrs` | 7.5% → 8.0% | 2.3% → 2.5% | 6.8% → 6.6% |
| `romeo-qsmrs+ismv-qsmrs+whqsm-qsmrs` | 8.1% → 8.1% | 2.2% → 2.2% | 9.2% → 8.6% |
| `romeo-qsmrs+pdf-qsmrs+ilsqr-qsmrs` | 7.7% → 8.2% | 2.2% → 2.2% | 4.3% → 4.2% |
| `laplacian-qsmrs+iharperella-qsmrs.wholerim+whqsm-qsmrs` | 8.6% → 8.2% | 2.5% → 2.3% | 11.8% → 10.3% |
| `romeo-qsmrs+pdf-qsmrs+whqsm-qsmrs.flatinmask` | 7.8% → 8.4% | 2.2% → 2.4% | 5.9% → 6.8% |
| `romeo-qsmrs+iharperella-qsmrs+fansi-nltgv-qsmrs` | 9.3% → 8.6% | 3.5% → 4.6% | 7.4% → 8.6% |
| `romeo-qsmrs+iharperella-qsmrs+fansi-nltv-qsmrs` | 9.4% → 8.6% | 3.7% → 4.7% | 6.7% → 8.2% |
| `romeo-qsmrs+pdf-qsmrs+fansi-nltgv-qsmrs` | 7.9% → 8.8% | 2.4% → 2.5% | 6.6% → 7.3% |
| `romeo-qsmrs+iharperella-qsmrs.wholerim+whqsm-qsmrs.flatinmask` | 7.7% → 8.8% | 1.9% → 2.4% | 5.9% → 6.2% |
| `laplacian-qsmrs+iharperella-qsmrs+whqsm-qsmrs` | 10.5% → 9.0% | 3.4% → 2.8% | 20.1% → 15.2% |
| `laplacian-qsmrs+lbv-qsmrs+fansi-nltgv-qsmrs` | 12.8% → 9.0% | 1.5% → 2.6% | 7.6% → 6.7% |
| `romeo-qsmrs+iharperella-qsmrs.wholerim+whqsm-qsmrs` | 10.3% → 11.7% | 2.6% → 2.9% | 9.7% → 11.1% |
| `romeo-qsmrs+iharperella-qsmrs+whqsm-qsmrs.flatinmask` | 11.2% → 12.9% | 3.1% → 4.2% | 11.5% → 12.1% |
| `romeo-qsmrs+iharperella-qsmrs+whqsm-qsmrs` | 17.8% → 19.5% | 4.9% → 6.8% | 14.9% → 14.5% |
