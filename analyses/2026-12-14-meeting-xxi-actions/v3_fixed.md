fixed local ROI values applied: 8396; pipelines: 61
| pipeline | simse17 k vs bridge j!=k | real local k vs bridge k (fixed) | real local k vs bridge k (published) | simse17 k vs real local k (fixed) | bridge test-retest |
|---|---|---|---|---|---|
| romeo-qsmrs+vsharp-qsmrs+ilsqr-qsmrs | 4.0 (0.960) | 1.1 (0.995) | 2.3 (0.984) | 3.4 (0.966) | 1.6 (1.011) |
| laplacian-qsmrs+vsharp-qsmrs+ilsqr-qsmrs | 2.4 (0.977) | 1.0 (1.007) | 1.0 (1.007) | 2.7 (0.973) | 2.3 (1.020) |
| romeo-qsmrs+vsharp-qsmrs+heidi-qsmrs.parity | 2.0 (0.980) | 2.9 (0.993) | 1.4 (0.986) | 2.3 (0.992) | 1.4 (1.013) |
| fit-ppm-complex-qsmrs.parity+pdf-qsmrs+medi-qsmrs | 2.4 (0.992) | 11.2 (0.888) | 11.2 (0.888) | 10.1 (1.100) | 2.8 (1.028) |
| laplacian-qsmrs.sti+vsharp-qsmrs+star-qsmrs | 5.2 (1.052) | 9.7 (1.097) | 9.7 (1.097) | 2.8 (0.972) | 2.0 (1.020) |
| laplacian-qsmrs.qsmart+qsmart-qsmrs.parity | 5.8 (0.945) | 11.4 (1.114) | 11.4 (1.114) | 10.5 (0.895) | 3.6 (1.012) |
| ukb-qsm | 3.0 (1.030) | 5.3 (1.053) | 5.3 (1.053) | 2.1 (0.982) | 2.1 (1.021) |
| median, all 61 (n=61) | 3.6 | 8.3 | 7.7 | 4.4 | 2.1 |
| median, ROMEO chains (fixed) (n=45) | 4.0 | 8.7 | 7.1 | 4.1 | 2.0 |
| median, non-ROMEO (n=16) | 3.1 | 8.0 | 8.0 | 4.9 | 2.3 |
