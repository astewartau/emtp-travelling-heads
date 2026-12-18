#!/usr/bin/env python3
"""toolbox_set.png, in ../figs.py style, from toolbox_numbers.json + per_pipeline_toolbox.csv."""
import json
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
BLUE, ORANGE, AQUA = '#2a78d6', '#eb6834', '#1baf7a'
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlesize': 12, 'axes.titleweight': 'bold', 'figure.dpi': 150, 'savefig.dpi': 200,
                     'savefig.bbox': 'tight'})
N = json.loads((HERE / 'toolbox_numbers.json').read_text())
t = pd.read_csv(HERE / 'per_pipeline_toolbox.csv')
tb = t[t.toolbox6].copy()
order = ['STI Suite STAR-QSM', 'STI Suite iLSQR', 'HEIDI', 'UK Biobank', 'MEDI toolbox', 'QSMART']
tb = tb.set_index('toolbox').loc[order]
sets = [('toolbox6', 'Toolbox set (6)', BLUE),
        ('good', f"Good pipelines ({N['good']['n']})", ORANGE), ('all', f"All pipelines ({N['all']['n']:,})", INK2)]
panels = [('bridge', 'inter_scanner_bridge', 'Inter-scanner, bridge'), ('local', 'inter_scanner_local', 'Inter-scanner, local'),
          ('test_retest', 'test_retest', 'Test-retest'), ('vs_bridge', 'vs_bridge', 'Local vs bridge')]
# decision 251 (B): each toolbox pipeline's full-pipeline simulation XSIM, the same score the good set uses
from analyse_toolbox import TOOLBOX6  # noqa: E402
SC = pd.read_csv(HERE.parent / 'scores_v11_algo.csv').set_index('pipeline').challenge2_xsim_full_pipeline
rows = [f'{p} (XSIM {SC[TOOLBOX6[p]]:.3f})' for p in order] + [''] + [s[1] for s in sets]
fig, axs = plt.subplots(1, 4, figsize=(14, 4.6), sharey=True)
for ax, (col, key, title) in zip(axs, panels):
    for j, p in enumerate(order):
        v = 100 * tb.loc[p, col]
        ax.scatter([v], [j], s=45, color=BLUE, zorder=3)
        ax.text(v + 0.35, j, f'{v:.1f}', va='center', fontsize=8.5, color=INK2)
    for k, (s, lab, c) in enumerate(sets):
        j = len(order) + 1 + k
        v = N[s]['headline'][key]
        ax.scatter([v], [j], s=70, marker='D', color=c, zorder=3)
        ax.text(v + 0.35, j, f'{v:.1f}', va='center', fontsize=8.5, color=INK2)
        ax.axvline(N['toolbox6']['headline'][key], color=BLUE, lw=0.8, ls=':', zorder=1) if k == 0 else None
    ax.set_title(title, loc='left'); ax.set_xlim(0, 14)
    ax.xaxis.grid(True, color=GRID); ax.set_axisbelow(True)
    ax.set_xlabel('median |a − 1| (%)')
axs[0].set_yticks(range(len(rows)), rows); axs[0].invert_yaxis()
axs[0].tick_params(axis='y', length=0)
fig.text(0.01, -0.04, 'Dots: each toolbox pipeline (median over its pairs). Diamonds: median over the set\'s pipelines. '
         'MEDI toolbox: 21 of 459 pairs excluded (|a − 1| > 2). XSIM: full-pipeline simulation score.', fontsize=9, color=INK2)
fig.suptitle('Toolbox pipelines vs the good pipelines (v12.2, 102 acquisitions)', x=0.01, ha='left', fontsize=13,
             fontweight='bold', y=1.03)
fig.savefig(HERE / 'toolbox_set.png'); plt.close(fig)
print('done')
