#!/usr/bin/env python3
"""EMTP meeting 30 Nov 2026, #2 figure sd_symmetry.png. Test-retest pair fits from the v12.2 regional chi
exactly as repo-v12/analysis/followup.py (emtp.pair_fits, non-excluded pairs, earlier run = x):
  left:  ln a over all test-retest pairs (all pipelines), bridge and local, with its mirror image (-ln a)
  right: per pipeline, SD of a as fitted vs order-symmetrised (followup.py's definitions)."""
import os, sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent
REPO = HERE.parent / 'repo-v12'   # all542 copy: regional chi restricted to set.txt
SET = set((HERE.parent / 'set.txt').read_text().split())
sys.path.insert(0, str(REPO / 'analysis'))
import emtp  # noqa: E402

OUT = Path(os.environ.get('FIGS_OUT', str(Path.home() / 'onedrive/research/projects/travelling-heads/2026-11-30-meeting/figures')))
BLUE, ORANGE = '#2a78d6', '#eb6834'
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlesize': 12, 'axes.titleweight': 'bold', 'figure.dpi': 150, 'savefig.dpi': 200,
                     'savefig.bbox': 'tight'})

cache = HERE / 'test_retest_fits.csv.gz'
if cache.exists():
    tr = pd.read_csv(cache)
else:
    orig = emtp.comparison_plan
    emtp.comparison_plan = lambda acq: [p for p in orig(acq) if p[0] == 'test_retest']
    f = emtp.pair_fits()
    tr = f[(f.excluded == '') & (f.comparison == 'test_retest')][['pipeline', 'protocol', 'run_x', 'run_y', 'slope']]
    tr.to_csv(cache, index=False)
assert set(tr.pipeline) == SET, tr.pipeline.nunique()
assert (tr.run_x < tr.run_y).all()
tr['lna'] = np.log(tr.slope)
g = tr.groupby(['pipeline', 'protocol'])
per = pd.DataFrame({'sd': g.slope.std(),
                    'sym': (tr.lna ** 2).groupby([tr.pipeline, tr.protocol]).agg(lambda v: np.sqrt(2 * v.sum() / (2 * len(v) - 1))),
                    'mean': g.slope.mean() - 1}).reset_index()
med = per.groupby('protocol')[['sd', 'sym', 'mean']].median() * 100
print(med.round(2)); print('pairs', tr.groupby('protocol').size().to_dict())

fig, axs = plt.subplots(2, 1, figsize=(6.4, 10.2), gridspec_kw={'hspace': 0.42})
ax = axs[0]
bins = np.linspace(-12, 12, 97)
for i, (prot, c) in enumerate((('bridge', BLUE), ('local', ORANGE))):
    v = 100 * tr[tr.protocol == prot].lna.values
    v = v[np.isfinite(v)]
    ax.hist(v, bins=bins, histtype='step', color=c, lw=1.8, density=True, label=f'{prot}: ln a')
    ax.hist(-v, bins=bins, histtype='step', color=c, lw=1.2, ls=(0, (2, 2)), density=True, label=f'{prot}: mirror, −ln a')
    m = v.mean()
    ax.axvline(m, color=c, lw=1.2)
    ax.text(m + (0.4 if m > 0 else -0.4), 0.212, f'pooled mean {m:+.2f} %'.replace('-', '−'), color=c, fontsize=9,
            ha='left' if m > 0 else 'right')
ax.axvline(0, color=INK2, lw=0.8, ls=':')
ax.set_xlabel('ln a (%), all test-retest pairs and pipelines\n(earlier run = x)'); ax.set_ylabel('density')
ax.set_xlim(-12, 12); ax.set_ylim(0, 0.23)
ax.yaxis.grid(True, color=GRID); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=8.5, loc='upper left', bbox_to_anchor=(0, 0.9))
ax.set_title('Pair order only flips the sign of ln a', loc='left')

ax = axs[1]
lim = 12
for prot, c in (('bridge', BLUE), ('local', ORANGE)):
    p = per[per.protocol == prot]
    ax.scatter(100 * p.sym.clip(upper=lim / 100), 100 * p.sd.clip(upper=lim / 100), s=6, alpha=0.35, color=c, lw=0,
               label=f'{prot}: median {med.loc[prot, "sd"]:.2f} % as fitted,\n    {med.loc[prot, "sym"]:.2f} % symmetrised')
    ax.scatter([med.loc[prot, 'sym']], [med.loc[prot, 'sd']], s=70, color=c, edgecolor='white', lw=1.2, zorder=4)
ax.plot([0, lim], [0, lim], color=INK2, lw=0.8)
ax.set_xlim(0, lim); ax.set_ylim(0, lim)
ax.set_xlabel('SD of a, order symmetrised (%)'); ax.set_ylabel('SD of a, as fitted (%)')
ax.grid(True, color=GRID); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=8.5, loc='upper left', markerscale=2.5)
ax.set_title('Per pipeline: as fitted vs symmetrised', loc='left')
fig.savefig(OUT / 'sd_symmetry.png'); plt.close(fig)
print('wrote', OUT / 'sd_symmetry.png')
