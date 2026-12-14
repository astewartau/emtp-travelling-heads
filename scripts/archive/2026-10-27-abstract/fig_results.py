"""Figure 3: (A) orthogonal-regression example, (B) per-pipeline |a-1| by comparison and protocol."""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.odr import ODR, Model, RealData

D = os.environ['EMTP_RESULTS']  # QSM-CI travelling-heads results export (v10)
pairs = pd.read_csv(f'{D}/pair_fits.csv')
regions = pd.read_csv(f'{D}/regional_chi_ppb.csv')
summ = pd.read_csv(f'{D}/pipeline_summary.csv')
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
BRIDGE, LOCAL = '#2a78d6', '#eb6834'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
ROIS = [c for c in regions.columns if c not in ('pipeline', 'acquisition', 'subject', 'scanner', 'protocol', 'run')]

fig = plt.figure(figsize=(9.2, 4.3), facecolor='white')
gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.25], wspace=0.38)

# A: example fits for one representative pipeline
PIPE = 'romeo-qsmrs+pdf-qsmrs+whqsm-qsmrs'
ax = fig.add_subplot(gs[0])
import json
RA = json.load(open('panelA_rois.json'))
REF = 's005002-site1-achieva-bridge-run1'
lim = (-70, 190)
ax.plot(lim, lim, color=GRID, lw=1.2, zorder=0)
for acq, lab, col, mk in [('s005002-site1-achieva-bridge-run2', 'Rescan, same scanner', INK2, 'o'),
                          ('s005002-site5-prisma-bridge-run1', 'Other scanner (Siemens Prisma)', BRIDGE, 's')]:
    k = [r for r in RA[REF] if r in RA[acq]]
    x = 1000 * np.array([RA[REF][r] for r in k]); y = 1000 * np.array([RA[acq][r] for r in k])
    pf = pairs[(pairs.pipeline == PIPE) & (pairs.acquisition_x == REF) & (pairs.acquisition_y == acq)].iloc[0]
    assert pf.n_rois == len(k)
    a, b = pf.slope, 1000 * pf.intercept_ppm
    ax.scatter(x, y, s=30, marker=mk, color=col, edgecolor='white', lw=0.8, zorder=3, label=f'{lab}: a = {a:.2f}')
    xx = np.array(lim); ax.plot(xx, a * xx + b, color=col, lw=1.6, zorder=2)
ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect('equal')
ax.set_xlabel('Reference scan: regional χ (ppb)'); ax.set_ylabel('Comparison scan: regional χ (ppb)')
ax.legend(frameon=False, fontsize=8.5, loc='upper left', bbox_to_anchor=(-0.05, -0.2), handletextpad=0.3)
ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.text(0.03, 0.97, 'SynthSeg regions (L/R)\none subject, bridge protocol\nROMEO + PDF + WH-QSM', transform=ax.transAxes,
        ha='left', va='top', fontsize=8, color=INK2)

# B: per-pipeline median |a-1|
ax = fig.add_subplot(gs[1])
cols = [('test_retest', 'bridge'), ('test_retest', 'local'), ('inter_scanner', 'bridge'), ('inter_scanner', 'local')]
data = [100 * summ[f'{c}_{p}_median_abs_slope_dev'].dropna().values for c, p in cols]
pos = [0.8, 1.2, 2.3, 2.7]
CAP = 25
for d, p, (c, prot) in zip(data, pos, cols):
    col = BRIDGE if prot == 'bridge' else LOCAL
    q5, q25, q50, q75, q95 = np.percentile(d, [5, 25, 50, 75, 95])
    ax.add_patch(plt.Rectangle((p - 0.15, q25), 0.3, q75 - q25, facecolor=col, alpha=0.22, edgecolor=col, lw=1.2))
    ax.plot([p - 0.15, p + 0.15], [q50, q50], color=col, lw=2.4, solid_capstyle='butt')
    ax.plot([p, p], [q5, q25], color=col, lw=1.2); ax.plot([p, p], [q75, min(q95, CAP)], color=col, lw=1.2)
    rng = np.random.default_rng(0)
    dd = np.clip(d, None, CAP)
    ax.scatter(p + rng.uniform(-0.11, 0.11, len(dd)), dd, s=3, color=col, alpha=0.25, lw=0, zorder=1)
    ax.text(p, q50, f' {q50:.1f}', fontsize=8.3, color=INK, ha='left', va='bottom', x=p + 0.16) if False else \
        ax.annotate(f'{q50:.1f}', (p + 0.16, q50), fontsize=8.3, color=INK, va='center', bbox=dict(fc='white', ec='none', pad=0.6))
    n_over = (d > CAP).sum()
    if n_over: ax.annotate(f'+{n_over}', (p, CAP), xytext=(0, 4), textcoords='offset points',
                           ha='center', fontsize=7.5, color=INK2)
ax.set_xticks([1, 2.5]); ax.set_xticklabels(['Test–retest\n(same scanner)', 'Inter-scanner\n(same protocol)'])
ax.set_xlim(0.4, 3.1); ax.set_ylim(0, CAP + 3)
ax.text(3.08, CAP + 2.2, f'(+n: pipelines above {CAP}%)', fontsize=7.5, color=INK2, ha='right')
ax.set_ylabel('Slope deviation |a − 1| (%)\nper pipeline, median over scan pairs')
ax.yaxis.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.scatter([], [], marker='s', s=40, color=BRIDGE, alpha=0.6, label='Bridge protocol')
ax.scatter([], [], marker='s', s=40, color=LOCAL, alpha=0.6, label='Local protocols')
ax.legend(frameon=False, fontsize=8.5, loc='upper left', borderaxespad=0)

for a, l in zip(fig.axes[:2], 'AB'):
    a.text(-0.02, 1.06, l, transform=a.transAxes, fontsize=14, fontweight='bold', color=INK, ha='right')
fig.savefig('fig3_results.png', dpi=300, bbox_inches='tight', facecolor='white')
for (c, p), d in zip(cols, data):
    print(c, p, np.percentile(d, [25, 50, 75, 95]).round(2), (d > CAP).sum())
