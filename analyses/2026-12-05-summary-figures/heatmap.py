"""Pipeline heatmap for the EMTP summary deck: inter-scanner median |a-1| (all pairs) for the crossed
Laplacian pipelines of the final 542 set, background removal (rows) x dipole inversion (columns).
usage: heatmap.py <per_pipeline_final.csv> <out.png>"""
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

INK, SOFT, LINE, BG = '#14213D', '#4A5568', '#D3D0C6', '#F7F6F2'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 14, 'axes.labelcolor': SOFT,
    'xtick.color': SOFT, 'ytick.color': SOFT, 'figure.facecolor': BG, 'savefig.facecolor': BG})
BFR = {'vsharp-qsmrs': 'V-SHARP', 'pdf-qsmrs.parity': 'PDF', 'lbv-qsmrs': 'LBV', 'resharp-qsmrs': 'RESHARP',
       'sharp-qsmrs': 'SHARP', 'ismv-qsmrs': 'iSMV', 'harperella-qsmrs.erode3': 'HARPERELLA',
       'iharperella-qsmrs.wholerim': 'iHARPERELLA', 'bfrnet-qsmrs': 'BFRnet', 'iqfm-qsmrs': 'iQFM'}
DIP = {'amp-pe-qsmrs': 'AMP-PE', 'fansi-nltgv-qsmrs': 'FANSI-TGV', 'fansi-nltv-qsmrs': 'FANSI-TV',
       'hdqsm-qsmrs': 'HD-QSM', 'heidi-qsmrs': 'HEIDI', 'ilsqr-qsmrs': 'iLSQR', 'ir2qsm-qsmrs': 'IR2QSM',
       'l1qsm-qsmrs': 'L1-QSM', 'lpcnn-qsmrs': 'LPCNN', 'lsqr-qsmrs': 'LSQR', 'medi-qsmrs': 'MEDI',
       'modl-qsm-qsmrs': 'MoDL-QSM', 'ndi-qsmrs': 'NDI', 'nltv-qsmrs': 'NLTV', 'qsmgan-qsmrs': 'QSMGAN',
       'qsmnet-plus-qsmrs': 'QSMnet+', 'qsmnet-qsmrs': 'QSMnet', 'qsmnetme-qsmrs': 'QSMnet-ME',
       'rts-qsmrs': 'RTS', 'star-qsmrs': 'STAR-QSM', 'tikhonov-qsmrs': 'Tikhonov', 'tkd-qsmrs': 'TKD',
       'tsvd-qsmrs': 'TSVD', 'tv-qsmrs': 'TV', 'whqsm-qsmrs.flatinmask': 'WH-QSM', 'xqsm-qsmrs': 'xQSM'}
d = pd.read_csv(sys.argv[1])
assert len(d) == 542
parts = d.pipeline.str.split('+', expand=True)
lap = d[(parts[0] == 'laplacian-qsmrs') & parts[2].isin(list(DIP))].copy()
lap['bfr'], lap['dip'] = parts[1].map(BFR), parts[2].map(DIP)
m = lap.pivot(index='bfr', columns='dip', values='all') * 100
assert m.shape == (10, 26) and not m.isna().any().any()
m = m.loc[m.median(axis=1).sort_values().index, m.median(axis=0).sort_values().index]
cmap = LinearSegmentedColormap.from_list('o', ['#F3E6DC', '#D98A5E', '#B4501F', '#5E2408'])
VMAX = 15
fig, ax = plt.subplots(figsize=(16.64, 6.4), dpi=150)
ax.imshow(np.minimum(m.values, VMAX), cmap=cmap, vmin=2, vmax=VMAX, aspect='auto')
for i in range(m.shape[0]):
    for j in range(m.shape[1]):
        v = m.values[i, j]
        ax.text(j, i, f'{v:.0f}' if v >= 10 else f'{v:.1f}', ha='center', va='center', fontsize=11,
                color='#F7F6F2' if v >= 8 else INK)
ax.set_xticks(range(m.shape[1]), m.columns, rotation=55, ha='right', rotation_mode='anchor')
ax.set_yticks(range(m.shape[0]), m.index)
ax.set_xticks(np.arange(-.5, m.shape[1]), minor=True); ax.set_yticks(np.arange(-.5, m.shape[0]), minor=True)
ax.grid(which='minor', color=BG, lw=2); ax.tick_params(which='minor', length=0); ax.tick_params(length=0)
for s in ax.spines.values(): s.set_visible(False)
ax.set_xlabel('Dipole inversion (sorted by median)'); ax.set_ylabel('Background removal')
fig.tight_layout()
fig.savefig(sys.argv[2])
print(m.values.min(), m.values.max(), np.median(m.values))
