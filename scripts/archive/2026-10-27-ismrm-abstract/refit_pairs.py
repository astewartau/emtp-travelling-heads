"""Refit every scan pair (orthogonal regression of per-hemisphere regional means) with and without the pallidum.
Writes ../data/refit_pairs.csv with slope, R^2 and Bland-Altman limits of agreement for both region sets."""
import json, os, numpy as np, pandas as pd
ROIS = os.environ['EMTP_REPRO_ROIS']  # QSM-CI repro_rois.json of the v10 campaign
runs = json.load(open(ROIS))['runs']
pairs = pd.read_csv('../data/qsmci_results/pair_fits.csv')
summ = pd.read_csv('../data/qsmci_results/pipeline_summary.csv')
pairs = pairs[pairs.pipeline.isin(set(summ[summ.n_steps == 3].pipeline))]
val = {}
for k, v in runs.items():
    if v['acq'].startswith('s00'):
        val[(v['pipeline'], v['acq'])] = {int(r): x for r, x in v['rois'].items() if x is not None}
PALLIDUM = {13, 52}

def fit(x, y):
    xm, ym = x.mean(), y.mean(); dx, dy = x - xm, y - ym
    sxx, syy, sxy = (dx * dx).sum(), (dy * dy).sum(), (dx * dy).sum()
    a = (syy - sxx + np.sqrt((syy - sxx) ** 2 + 4 * sxy ** 2)) / (2 * sxy)  # orthogonal (Deming, ratio 1)
    r = sxy / np.sqrt(sxx * syy)
    d = y - x
    return a, ym - a * xm, r * r, 1.96 * d.std(ddof=1), d.mean()

rows = []
for t in pairs.itertuples():
    X, Y = val.get((t.pipeline, t.acquisition_x)), val.get((t.pipeline, t.acquisition_y))
    if X is None or Y is None: continue
    common = sorted(set(X) & set(Y))
    out = {'pipeline': t.pipeline, 'comparison': t.comparison, 'protocol_x': t.protocol_x, 'protocol_y': t.protocol_y,
           'acquisition_x': t.acquisition_x, 'acquisition_y': t.acquisition_y, 'slope_stored': t.slope}
    for tag, rs in [('all', common), ('nopal', [r for r in common if r not in PALLIDUM])]:
        x = np.array([X[r] for r in rs]); y = np.array([Y[r] for r in rs])
        a, b, R2, loa, bias = fit(x, y)
        out.update({f'slope_{tag}': a, f'R2_{tag}': R2, f'loa_ppb_{tag}': 1000 * loa, f'bias_ppb_{tag}': 1000 * bias, f'n_{tag}': len(rs)})
    rows.append(out)
df = pd.DataFrame(rows)
df.to_csv('../data/refit_pairs.csv', index=False)
print(len(df), 'pairs; refit vs stored slope: max |diff| =', (df.slope_all - df.slope_stored).abs().max().round(4),
      ' median |diff| =', (df.slope_all - df.slope_stored).abs().median().round(5))
