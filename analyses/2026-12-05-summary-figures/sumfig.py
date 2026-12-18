"""Agreement figure for the EMTP summary deck: per-pipeline median |a-1| on the final 542-pipeline set.
usage: sumfig.py <per_pipeline_final.csv> <out.png>"""
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BLUE, ORANGE, GREY, INK, SOFT, LINE, BG = '#1F5FA8', '#B4501F', '#6B7280', '#14213D', '#4A5568', '#D3D0C6', '#F7F6F2'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 15, 'axes.edgecolor': LINE,
    'axes.labelcolor': SOFT, 'xtick.color': SOFT, 'ytick.color': SOFT, 'axes.spines.top': False,
    'axes.spines.right': False, 'figure.facecolor': BG, 'axes.facecolor': BG, 'savefig.facecolor': BG})
d = pd.read_csv(sys.argv[1])
assert len(d) == 542
cols = [('test_retest', 'Test-retest\n(same scanner)', GREY), ('bridge', 'Inter-scanner\nbridge', BLUE),
        ('local', 'Inter-scanner\nlocal', ORANGE), ('vs_bridge', 'Local vs bridge\n(same scanner)', GREY)]
TOP = 20
fig, ax = plt.subplots(figsize=(16.64, 5.6), dpi=150)
rng = np.random.default_rng(0)
for i, (c, lab, col) in enumerate(cols):
    x = d[c].dropna().to_numpy() * 100
    ax.boxplot([np.minimum(x, TOP)], positions=[i], widths=0.42, whis=(5, 95), showfliers=False,
               patch_artist=True, medianprops=dict(color=INK, lw=2.5),
               boxprops=dict(facecolor=col, alpha=0.18, edgecolor=col, lw=1.5),
               whiskerprops=dict(color=col, lw=1.5), capprops=dict(color=col, lw=1.5))
    j = rng.uniform(-0.17, 0.17, len(x))
    inside = x <= TOP
    ax.scatter(i + j[inside], x[inside], s=9, color=col, alpha=0.35, lw=0)
    ax.scatter(i + j[~inside], np.full((~inside).sum(), TOP), s=22, marker='^', color=col, alpha=0.7, lw=0)
    m = np.median(x)
    ax.text(i + 0.27, m, f'{m:.1f} %', va='center', ha='left', fontsize=17, fontweight='bold', color=INK)
    if (~inside).sum():
        ax.text(i, TOP + 0.6, f'{(~inside).sum()} above {TOP} %', ha='center', va='bottom', fontsize=12, color=SOFT)
ax.set_xticks(range(len(cols)), [c[1] for c in cols])
ax.set_xlim(-0.6, len(cols) - 0.3)
ax.set_ylim(0, TOP + 2)
ax.set_ylabel('Slope deviation |a − 1| (%)\nmedian over scan pairs, per pipeline')
ax.yaxis.grid(True, color=LINE, lw=0.8); ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(sys.argv[2])
