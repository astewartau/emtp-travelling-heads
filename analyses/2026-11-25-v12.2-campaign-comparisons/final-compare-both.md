# Harmonization payload comparison: `fde3619` → `final`

## harmonization

Pipelines: 1356 → 1356 (1352 in both, 4 new, 4 gone). Acquisitions: 102 → 102.

- **inter-scanner** (1352 shared pipelines, median 72 shared pairs each): median |a−1| 3.8% → 3.6%; 398 better, 280 worse by more than 0.5 points, 674 about the same
  - methods that moved most (median over their pipelines):
    - dipole `inr-qsm` (4 pipelines): 7.6% → 5.8%
    - bfr `pdf-qsmrs.erode3` (60 pipelines): 5.1% → 4.1%
    - dipole `modl-qsm-qsmrs` (44 pipelines): 3.4% → 2.6%
    - dipole `heidi-qsmrs` (44 pipelines): 3.8% → 3.0%
    - dipole `heidi-qsmrs.parity` (44 pipelines): 3.7% → 3.0%
    - bfr `harperella-qsmrs.sti` (60 pipelines): 6.9% → 7.5%
  - biggest single-pipeline shifts:
    - `laplacian-qsmrs+pdf-qsmrs+star-qsmrs.sti`: 11.4% → 2.8%
    - `laplacian-qsmrs+pdf-qsmrs.parity+star-qsmrs.sti`: 10.9% → 2.9%
    - `romeo-qsmrs+pdf-qsmrs.parity+qsmnet-plus-qsmrs`: 5.3% → 12.8%
    - `romeo-qsmrs+harperella-qsmrs.sti+tv-qsmrs`: 27.6% → 20.2%
    - `laplacian-qsmrs+pdf-qsmrs+whqsm-qsmrs`: 11.2% → 4.1%
- **test-retest** (1352 shared pipelines, median 30 shared pairs each): median |a−1| 2.4% → 2.4%; 139 better, 229 worse by more than 0.5 points, 984 about the same
  - methods that moved most (median over their pipelines):
    - bfr `harperella-qsmrs` (60 pipelines): 2.8% → 3.4%
    - dipole `qsmnet-plus-qsmrs` (44 pipelines): 2.2% → 2.7%
    - bfr `ismv-qsmrs.qsmjl` (60 pipelines): 3.0% → 3.5%
  - biggest single-pipeline shifts:
    - `romeo-qsmrs+harperella-qsmrs.sti+tv-qsmrs`: 6.9% → 12.6%
    - `romeo-qsmrs+iharperella-qsmrs+whqsm-qsmrs`: 7.3% → 11.9%
    - `romeo-qsmrs+harperella-qsmrs+tv-qsmrs`: 5.0% → 9.0%
    - `romeo-qsmrs+iharperella-qsmrs.wholerim+tv-qsmrs`: 2.5% → 6.3%
    - `laplacian-qsmrs+lbv-qsmrs.erode3+modl-qsm-qsmrs`: 5.4% → 2.0%
- **vs bridge** (1352 shared pipelines, median 15 shared pairs each): median |a−1| 5.9% → 7.0%; 447 better, 572 worse by more than 0.5 points, 333 about the same
  - methods that moved most (median over their pipelines):
    - dipole `inr-qsm` (4 pipelines): 14.9% → 59.7%
    - bfr `lbv-qsmrs` (60 pipelines): 17.8% → 38.6%
    - bfr `pdf-qsmrs.parity` (61 pipelines): 10.4% → 29.8%
    - bfr `pdf-qsmrs` (65 pipelines): 12.7% → 31.8%
    - bfr `lbv-qsmrs.erode3` (60 pipelines): 10.3% → 24.9%
    - bfr `pdf-qsmrs.erode3` (60 pipelines): 7.9% → 22.2%
  - biggest single-pipeline shifts:
    - `laplacian-qsmrs+pdf-qsmrs+inr-qsm`: 3.6% → 102.8%
    - `laplacian-qsmrs+lbv-qsmrs+star-qsmrs`: 7.8% → 77.8%
    - `laplacian-qsmrs+lbv-qsmrs+fansi-nltgv-qsmrs`: 30.3% → 88.6%
    - `laplacian-qsmrs+lbv-qsmrs+star-qsmrs.sti`: 3.5% → 60.1%
    - `laplacian-qsmrs+pdf-qsmrs+hdqsm-qsmrs`: 4.4% → 57.7%

## harmonization-pilot

Pipelines: 1356 → 1356 (1356 in both, 0 new, 0 gone). Acquisitions: 23 → 23.

- **inter-scanner** (1356 shared pipelines, median 33 shared pairs each): median |a−1| 4.6% → 5.7%; 300 better, 755 worse by more than 0.5 points, 301 about the same
  - methods that moved most (median over their pipelines):
    - dipole `whqsm-qsmrs` (44 pipelines): 5.2% → 12.2%
    - bfr `harperella-qsmrs` (60 pipelines): 6.5% → 12.6%
    - bfr `lbv-qsmrs` (60 pipelines): 6.1% → 11.5%
    - bfr `harperella-qsmrs.erode3` (60 pipelines): 4.1% → 8.7%
    - bfr `harperella-qsmrs.sti` (60 pipelines): 7.2% → 11.1%
    - dipole `inr-qsm` (4 pipelines): 21.2% → 18.5%
  - biggest single-pipeline shifts:
    - `romeo-qsmrs+harperella-qsmrs.sti+star-qsmrs.sti`: 15.0% → 48.4%
    - `romeo-qsmrs+harperella-qsmrs.sti+star-qsmrs`: 15.3% → 48.5%
    - `romeo-qsmrs+harperella-qsmrs.sti+amp-pe-qsmrs`: 9.3% → 38.4%
    - `romeo-qsmrs+ismv-qsmrs.qsmjl+tv-qsmrs`: 6.5% → 32.2%
    - `romeo-qsmrs+ismv-qsmrs.qsmjl+whqsm-qsmrs`: 6.4% → 25.9%
- **test-retest** (1356 shared pipelines, median 22 shared pairs each): median |a−1| 3.2% → 3.9%; 214 better, 765 worse by more than 0.5 points, 377 about the same
  - methods that moved most (median over their pipelines):
    - dipole `whqsm-qsmrs` (44 pipelines): 4.3% → 9.3%
    - bfr `lbv-qsmrs` (60 pipelines): 3.7% → 8.2%
    - bfr `harperella-qsmrs.sti` (60 pipelines): 5.0% → 7.8%
    - bfr `harperella-qsmrs` (60 pipelines): 4.3% → 6.5%
    - dipole `tv-qsmrs` (44 pipelines): 4.1% → 5.8%
    - bfr `lbv-qsmrs.erode3` (60 pipelines): 2.6% → 4.3%
  - biggest single-pipeline shifts:
    - `romeo-qsmrs+iharperella-qsmrs+whqsm-qsmrs`: 7.8% → 20.1%
    - `romeo-qsmrs+lbv-qsmrs+star-qsmrs.sti`: 6.8% → 18.8%
    - `romeo-qsmrs+lbv-qsmrs+star-qsmrs`: 6.7% → 18.7%
    - `romeo-qsmrs+harperella-qsmrs.sti+hdqsm-qsmrs`: 6.4% → 18.0%
    - `romeo-qsmrs+ismv-qsmrs.qsmjl+whqsm-qsmrs`: 5.4% → 16.6%
- **vs bridge** (1356 shared pipelines, median 17 shared pairs each): median |a−1| 5.4% → 7.9%; 279 better, 900 worse by more than 0.5 points, 177 about the same
  - methods that moved most (median over their pipelines):
    - dipole `whqsm-qsmrs` (44 pipelines): 14.2% → 28.1%
    - dipole `tv-qsmrs` (44 pipelines): 5.9% → 19.6%
    - bfr `harperella-qsmrs` (60 pipelines): 6.5% → 14.6%
    - dipole `qsmart-qsmrs.parity` (3 pipelines): 11.2% → 4.1%
    - dipole `qsmart-qsmrs` (3 pipelines): 11.2% → 4.1%
    - bfr `harperella-qsmrs.sti` (60 pipelines): 6.5% → 13.7%
  - biggest single-pipeline shifts:
    - `romeo-qsmrs+lbv-qsmrs+whqsm-qsmrs.flatinmask`: 43.0% → 156.2%
    - `romeo-qsmrs+ismv-qsmrs.qsmjl+tv-qsmrs`: 3.9% → 104.7%
    - `romeo-qsmrs+lbv-qsmrs+tv-qsmrs`: 41.7% → 96.8%
    - `romeo-qsmrs+ismv-qsmrs.qsmjl+whqsm-qsmrs`: 6.2% → 61.2%
    - `romeo-qsmrs+harperella-qsmrs+whqsm-qsmrs`: 19.1% → 69.2%

