#!/usr/bin/env python3
"""figures for the EMTP meeting 30 Nov 2026, from numbers.json / per_pipeline.csv (analyse.py) and the
ROMEO-mode check (handover 2026-11-25-emtp-qsmnet-romeo-check.md, numbers copied below)."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
OUT = Path(__import__("os").environ.get("FIGS_OUT", str(Path.home() / "onedrive/research/projects/travelling-heads/2026-11-30-meeting/figures")))
BLUE, ORANGE, AQUA = '#2a78d6', '#eb6834', '#1baf7a'
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlesize': 12, 'axes.titleweight': 'bold', 'figure.dpi': 150, 'savefig.dpi': 200,
                     'savefig.bbox': 'tight'})
N = json.loads((HERE / 'numbers.json').read_text())


def bars(ax, labels, series, colors, names, fmt='{:.1f}', ylabel='median |a − 1| (%)'):
    x = np.arange(len(labels)); w = 0.8 / len(series)
    for i, (s, c, n) in enumerate(zip(series, colors, names)):
        xs = x - 0.4 + w / 2 + i * w
        ax.bar(xs, s, w - 0.03, color=c, label=n, zorder=2)
        for xi, v in zip(xs, s):
            ax.text(xi, v + 0.15, fmt.format(v), ha='center', va='bottom', fontsize=8.5, color=INK2)
    ax.set_xticks(x, labels); ax.set_ylabel(ylabel)
    ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)


# 1. headline by field map: update B -> v12.2 (dumbbell)
t = pd.read_csv(HERE / 'per_pipeline.csv')
fams = ['Laplacian', 'Laplacian (STI)', 'ROMEO', 'Other']
cols = [('all', 'Inter-scanner'), ('test_retest', 'Test-retest'), ('vs_bridge', 'Local vs bridge')]
fig, axs = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True)
for ax, (c, title) in zip(axs, cols):
    for j, f in enumerate(fams):
        sub = t[t.family == f]
        u = 100 * sub[sub.version == 'update_b'][c].median(); v = 100 * sub[sub.version == 'v12_2'][c].median()
        ax.plot([u, v], [j, j], color=GRID, lw=3, zorder=1)
        ax.scatter([u], [j], s=60, color=INK2, zorder=3, label='v11 (update B)' if j == 0 else None)
        ax.scatter([v], [j], s=60, color=BLUE, zorder=3, label='v12.2' if j == 0 else None)
        ax.text(max(u, v) + 0.25, j, f'{u:.1f} → {v:.1f}', va='center', fontsize=9, color=INK2)
    allu = 100 * t[t.version == 'update_b'][c].median(); allv = 100 * t[t.version == 'v12_2'][c].median()
    ax.set_title(f'{title}: all {allu:.1f} → {allv:.1f} %', loc='left')
    ax.set_xlim(0, 9); ax.xaxis.grid(True, color=GRID); ax.set_axisbelow(True)
    ax.set_xlabel('median |a − 1| (%)' if c == 'test_retest' else '')
counts = t[t.version == 'v12_2'].family.value_counts()
axs[0].set_yticks(range(len(fams)), [f'{f} ({counts.get(f, 0)})' for f in fams]); axs[0].invert_yaxis()
axs[2].legend(loc='center right', frameon=False, fontsize=9)
fig.suptitle('Agreement by field-mapping method, v11 (update B) vs v12.2, 1,356 pipelines', x=0.01, ha='left',
             fontsize=13, fontweight='bold', y=1.03)
fig.savefig(OUT / 'v12_by_fieldmap.png'); plt.close(fig)

# 2. #14 bridge vs local, v12.2, all pipelines and top 10 %
fig, axs = plt.subplots(2, 1, figsize=(11, 8.5), sharey=True, gridspec_kw={'hspace': 0.6})
keys = [('different', 'Different locals\n(4 subjects)'), ('different_without_s002001', 'Different locals\nwithout s002001'),
        ('similar', 'Similar locals'), ('all_pairs', 'All pairs'), ('all_pairs_without_s002001', 'All pairs\nwithout s002001')]
for ax, (p, title) in zip(axs, [('all', 'All 1,356 pipelines'), ('top10', f"Top 10 % by v11 simulation XSIM ({N['good_pipelines_n']} pipelines)")]):
    d = N['v12_2']['differing'][p]
    bars(ax, [f"{lab}\nbridge lower: {d[k]['bridge_lower']} %" for k, lab in keys],
         [[d[k]['bridge'] for k, _ in keys], [d[k]['local'] for k, _ in keys]], [BLUE, ORANGE], ['bridge', 'local'])
    ax.set_title(title, loc='left'); ax.tick_params(axis='x', labelsize=8.5)
fig.text(0.01, 0.0, '"bridge lower" = share of pipelines whose bridge |a − 1| is below their local |a − 1|.', fontsize=9, color=INK2)
axs[0].legend(frameon=False, loc='upper left')
fig.suptitle('Inter-scanner agreement, bridge vs local on the same scanner pairs and runs (v12.2)', x=0.01, ha='left',
             fontsize=13, fontweight='bold', y=0.97)
fig.savefig(OUT / 'v12_bridge_vs_local_differing.png'); plt.close(fig)

# 3. #8 vendor pairs, v12.2
v = N['v12_2']['vendor']
order = ['Siemens vs Siemens, same site', 'Philips vs Philips', 'Philips vs Siemens', 'GE vs Philips', 'GE vs Siemens, same site']
fig, axs = plt.subplots(2, 1, figsize=(11, 8.5), sharey=True, gridspec_kw={'hspace': 0.6})
for ax, (suf, title) in zip(axs, [('', 'All 1,356 pipelines'), ('_top10', f"Top 10 % by v11 simulation XSIM ({N['good_pipelines_n']} pipelines)")]):
    bars(ax, [o.replace(', same site', '\n(same site)') + f"\n{v[o]['scanner_pairs']} pairs, {v[o]['subjects']} subj." for o in order],
         [[v[o]['bridge' + suf] for o in order], [v[o]['local' + suf] for o in order]], [BLUE, ORANGE], ['bridge', 'local'])
    ax.set_title(title, loc='left'); ax.tick_params(axis='x', labelsize=8.5)
axs[0].legend(frameon=False, loc='upper left')
fig.suptitle('Inter-scanner agreement by vendor pair (v12.2)', x=0.01, ha='left', fontsize=13, fontweight='bold', y=0.97)
fig.savefig(OUT / 'v12_vendor_pairs.png'); plt.close(fig)

# 4. ROMEO mode check (handover 2026-11-25-emtp-qsmnet-romeo-check.md)
chains = ['ROMEO + V-SHARP\n+ QSMnet', 'ROMEO + V-SHARP\n+ QSMnet+', 'ROMEO + iSMV\n+ QSMnet', 'ROMEO + iSMV\n+ QSMnet+']
vsb = {'t0': [12.7, 26.1, 23.6, 41.4], 't05': [6.4, 6.4, 6.7, 9.5], 'indiv': [5.1, 7.1, 5.7, 8.2]}
isc = {'t0': [14.2, 13.6, 17.4, 16.9], 't05': [4.6, 7.9, 9.9, 13.1], 'indiv': [3.7, 8.4, 11.2, 11.9]}
names = ['template, tuu 0 (v12.2 default)', 'template, tuu 0.5 (next release)', 'individual (pre-v12)']
fig, axs = plt.subplots(2, 1, figsize=(11, 8.5), sharey=True, gridspec_kw={'hspace': 0.6})
for ax, (d, title) in zip(axs, [(isc, 'Inter-scanner'), (vsb, 'Local vs bridge')]):
    bars(ax, chains, [d['t0'], d['t05'], d['indiv']], [ORANGE, BLUE, AQUA], names)
    ax.set_title(title, loc='left'); ax.tick_params(axis='x', labelsize=9)
axs[0].legend(frameon=False, loc='upper left', fontsize=9)
fig.suptitle('QSMnet on ROMEO field maps: ROMEO mode, all 102 EMTP acquisitions', x=0.01, ha='left', fontsize=13,
             fontweight='bold', y=0.97)
fig.savefig(OUT / 'romeo_mode_qsmnet.png'); plt.close(fig)

# 5. Pilot dataset: same check
chains = ['ROMEO + V-SHARP\n+ iLSQR', 'ROMEO + V-SHARP\n+ STAR', 'ROMEO + HARPERELLA\n+ iLSQR', 'ROMEO + HARPERELLA\n+ STAR']
isc = {'t0': [3.4, 3.7, 15.3, 42.4], 't05': [3.4, 3.1, 11.9, 21.3], 'indiv': [3.6, 3.3, 9.2, 10.9]}
fig, ax = plt.subplots(figsize=(10, 4.2))
bars(ax, chains, [isc['t0'], isc['t05'], isc['indiv']], [ORANGE, BLUE, AQUA], names)
ax.tick_params(axis='x', labelsize=9); ax.legend(frameon=False, loc='upper left', fontsize=9)
ax.set_title('Pilot dataset (23 acquisitions): inter-scanner agreement by ROMEO mode', loc='left')
fig.savefig(OUT / 'romeo_mode_pilot.png'); plt.close(fig)
print('done')
