"""Figure 3 proposals: (A) regression example with slope, R^2 and limits of agreement; (B) per-pipeline |a-1|;
(C) option 1 = per-pipeline |a-1| vs R^2 (inter-scanner), option 2 = per-pipeline limits of agreement."""
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
BRIDGE, LOCAL = '#2a78d6', '#eb6834'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})

d = pd.read_csv('../data/refit_pairs.csv')          # all 25 regions, 624 three-step pipelines
d = d[(d.slope_all - 1).abs() <= 2]                 # same exclusion as the QSM-CI export
d['prot'] = np.where(d.protocol_x == d.protocol_y, d.protocol_x, 'x')
d['dev'] = 100 * (d.slope_all - 1).abs()
pp = d[d.comparison != 'inter_protocol'].groupby(['pipeline', 'comparison', 'prot'])[['dev', 'R2_all', 'loa_ppb_all']].median()
COLS = [('test_retest', 'bridge'), ('test_retest', 'local'), ('inter_scanner', 'bridge'), ('inter_scanner', 'local')]
get = lambda m, c, p: pp.xs((c, p), level=('comparison', 'prot'))[m].values


def panel_a(ax):
    PIPE, REF = 'romeo-qsmrs+pdf-qsmrs+whqsm-qsmrs', 's005002-site1-achieva-bridge-run1'
    RA = json.load(open('../data/panelA_rois.json'))
    lim = (-70, 190)
    ax.plot(lim, lim, color=GRID, lw=1.2, zorder=0)
    for acq, lab, col, mk in [('s005002-site1-achieva-bridge-run2', 'Rescan, same scanner', INK2, 'o'),
                              ('s005002-site5-prisma-bridge-run1', 'Other scanner (Prisma)', BRIDGE, 's')]:
        k = [r for r in RA[REF] if r in RA[acq]]
        x = 1000 * np.array([RA[REF][r] for r in k]); y = 1000 * np.array([RA[acq][r] for r in k])
        f = d[(d.pipeline == PIPE) & (d.acquisition_x == REF) & (d.acquisition_y == acq)].iloc[0]
        a = f.slope_all; b = y.mean() - a * x.mean()
        ax.scatter(x, y, s=30, marker=mk, color=col, edgecolor='white', lw=0.8, zorder=3,
                   label=f'{lab}\na = {a:.2f},  R² = {f.R2_all:.2f},  LoA ±{f.loa_ppb_all:.0f} ppb')
        xx = np.array(lim); ax.plot(xx, a * xx + b, color=col, lw=1.6, zorder=2)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect('equal')
    ax.set_xlabel('Reference scan: regional χ (ppb)'); ax.set_ylabel('Comparison scan: regional χ (ppb)')
    ax.legend(frameon=False, fontsize=8.3, loc='upper left', bbox_to_anchor=(-0.05, -0.2), handletextpad=0.3, labelspacing=0.8)
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.text(0.03, 0.97, 'SynthSeg regions (L/R)\none subject, bridge protocol\nROMEO + PDF + WH-QSM', transform=ax.transAxes,
            ha='left', va='top', fontsize=8, color=INK2)


def panel_box(ax, metric, scale, cap, ylabel, fmt):
    pos = [0.8, 1.2, 2.3, 2.7]
    for (c, p), x in zip(COLS, pos):
        v = scale * get(metric, c, p); col = BRIDGE if p == 'bridge' else LOCAL
        q5, q25, q50, q75, q95 = np.percentile(v, [5, 25, 50, 75, 95])
        ax.add_patch(plt.Rectangle((x - 0.15, q25), 0.3, q75 - q25, facecolor=col, alpha=0.22, edgecolor=col, lw=1.2))
        ax.plot([x - 0.15, x + 0.15], [q50, q50], color=col, lw=2.4, solid_capstyle='butt')
        ax.plot([x, x], [q5, q25], color=col, lw=1.2); ax.plot([x, x], [q75, min(q95, cap)], color=col, lw=1.2)
        rng = np.random.default_rng(0)
        ax.scatter(x + rng.uniform(-0.11, 0.11, len(v)), np.clip(v, None, cap), s=3, color=col, alpha=0.25, lw=0, zorder=1)
        ax.annotate(fmt.format(q50), (x + 0.16, q50), fontsize=8.3, color=INK, va='center', bbox=dict(fc='white', ec='none', pad=0.6))
        n = (v > cap).sum()
        if n: ax.annotate(f'+{n}', (x, cap), xytext=(0, 4), textcoords='offset points', ha='center', fontsize=7.5, color=INK2)
    ax.set_xticks([1, 2.5]); ax.set_xticklabels(['Test–retest\n(same scanner)', 'Inter-scanner\n(same protocol)'])
    ax.set_xlim(0.4, 3.1); ax.set_ylim(0, cap * 1.12)
    ax.set_ylabel(ylabel); ax.yaxis.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)


def legend_protocols(ax, loc='upper left'):
    ax.scatter([], [], marker='s', s=40, color=BRIDGE, alpha=0.6, label='Bridge protocol')
    ax.scatter([], [], marker='s', s=40, color=LOCAL, alpha=0.6, label='Local protocols')
    ax.legend(frameon=False, fontsize=8.5, loc=loc, borderaxespad=0)


def panel_scatter(ax):
    for p, col in [('local', LOCAL), ('bridge', BRIDGE)]:
        x = get('dev', 'inter_scanner', p); y = get('R2_all', 'inter_scanner', p)
        ax.scatter(np.clip(x, None, 25), np.clip(y, 0.6, None), s=9, color=col, alpha=0.45, lw=0)
    ax.add_patch(plt.Rectangle((0, 0.9), 5, 0.11, facecolor='#1baf7a', alpha=0.08, edgecolor='#1baf7a', lw=1, ls='--'))
    ax.set_xlim(0, 25.5); ax.set_ylim(0.6, 1.01)
    ax.set_xlabel('Inter-scanner slope deviation |a − 1| (%)'); ax.set_ylabel('Inter-scanner R²')
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)


for name, third in [('fig3_option1_slope_vs_R2', 'scatter'), ('fig3_option2_limits_of_agreement', 'loa')]:
    fig = plt.figure(figsize=(13.6, 4.4), facecolor='white')
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1.1, 1.1], wspace=0.42)
    a1, a2, a3 = (fig.add_subplot(gs[i]) for i in range(3))
    panel_a(a1)
    panel_box(a2, 'dev', 1, 25, 'Slope deviation |a − 1| (%)\nper pipeline, median over scan pairs', '{:.1f}')
    legend_protocols(a2)
    if third == 'scatter':
        panel_scatter(a3); legend_protocols(a3, loc='lower left')
    else:
        panel_box(a3, 'loa_ppb_all', 1, 60, 'Limits of agreement (± ppb)\nper pipeline, median over scan pairs', '±{:.0f}')
    for a, l in zip((a1, a2, a3), 'ABC'):
        a.text(-0.02, 1.06, l, transform=a.transAxes, fontsize=14, fontweight='bold', color=INK, ha='right')
    fig.savefig(f'../proposals/{name}.png', dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
print('ok')
