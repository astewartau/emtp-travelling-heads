"""Figure of Table 1: sources of spread in mean putamen susceptibility (SD, ppb), by protocol."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

t = pd.read_csv('../abstract/table1_spread.csv', index_col=0)  # written by spread_table.py
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
SERIES = [('Bridge', '#2a78d6', 'Bridge protocol'), ('Local', '#eb6834', 'Local protocols')]
PROTOCOL_COL = '#8a8984'  # the protocol row compares the two protocols, so it has one bar
LABELS = {
    'Rescan': ('Rescan', 'same session, different run'),
    'Protocol': ('Protocol', 'same scanner, local vs bridge'),
    'Scanner': ('Scanner', 'same protocol, different scanner'),
    'Pipeline': ('Pipeline', 'same scan, different pipeline'),
    'Between subjects': ('Between subjects', 'same pipeline and scanner'),
}
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'xtick.color': INK2, 'ytick.color': INK,
                     'axes.spines.top': False, 'axes.spines.right': False})

rows = list(t.index)
fig, ax = plt.subplots(figsize=(8.2, 4.6), facecolor='white')
H, GAP = 0.24, 0.04
for i, row in enumerate(rows):
    present = [('Both', PROTOCOL_COL)] if row == 'Protocol' else [(k, c) for k, c, _ in SERIES]
    n = len(present)
    for j, (k, col) in enumerate(present):
        y = i + (j - (n - 1) / 2) * (H + GAP)
        v = t.loc[row, k]
        ax.barh(y, v, height=H, color=col)
        ax.annotate(f'{v:.1f}', (v, y), xytext=(4, 0), textcoords='offset points', va='center',
                    fontsize=9.5, color=INK)
ax.set_yticks(range(len(rows)))
ax.set_yticklabels([f'{LABELS[r][0]}\n' for r in rows], fontsize=10.5, fontweight='bold')
for i, r in enumerate(rows):  # secondary line of the row label in muted ink
    ax.annotate(LABELS[r][1], (0, i), xycoords=('axes fraction', 'data'), xytext=(-8, -7), textcoords='offset points',
                ha='right', va='center', fontsize=8.8, color=INK2)
ax.invert_yaxis()
ax.set_xlim(0, t.max().max() * 1.12)
ax.set_xlabel('SD of mean putamen susceptibility (ppb)', color=INK)
ax.xaxis.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0, pad=8)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=c, label=lab) for _, c, lab in SERIES], frameon=False, fontsize=9.5,
          loc='lower left', bbox_to_anchor=(0, 1.01), ncol=3, handlelength=1.2, borderaxespad=0)
fig.savefig('../figures/fig4_sources_of_variability.png', dpi=300, bbox_inches='tight', facecolor='white')
