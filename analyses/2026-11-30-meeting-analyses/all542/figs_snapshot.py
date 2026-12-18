#!/usr/bin/env python3
"""snapshot-style figures for the EMTP meeting 30 Nov 2026 (no version labels or version comparisons).
Same data as figs.py sections 2-3 (numbers.json) and conversion_v11set.py (conversion-v11set/, plotted unchanged
except the footnote). Good pipelines = D9 top 10 % by full-pipeline simulation XSIM, 54 pipelines."""
import json, os, sys, shutil, tempfile
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent
MYOUT = Path(os.environ.get("FIGS_OUT", str(Path.home() / "onedrive/research/projects/travelling-heads/2026-11-30-meeting/figures")))
os.environ['FIGS_OUT'] = tempfile.mkdtemp()          # figs.py's own outputs go to a throwaway dir
src = (HERE / 'figs.py').read_text().split('# 2. #14')[0]   # helpers and style only
src = src.split('# 1. headline')[0]
exec(compile(src, 'figs.py', 'exec'))
GOOD = f"Good pipelines: top 10 % by simulation XSIM ({N['good_pipelines_n']} pipelines)"

fig, axs = plt.subplots(2, 1, figsize=(11, 8.5), sharey=True, gridspec_kw={'hspace': 0.6})
keys = [('different', 'Different locals\n(4 subjects)'), ('different_without_s002001', 'Different locals\nwithout s002001'),
        ('similar', 'Similar locals'), ('all_pairs', 'All pairs'), ('all_pairs_without_s002001', 'All pairs\nwithout s002001')]
for ax, (p, title) in zip(axs, [('all', f"All {N['n_pipelines']:,} pipelines"), ('top10', GOOD)]):
    d = N['v12_2']['differing'][p]
    bars(ax, [f"{lab}\nbridge lower: {d[k]['bridge_lower']} %" for k, lab in keys],
         [[d[k]['bridge'] for k, _ in keys], [d[k]['local'] for k, _ in keys]], [BLUE, ORANGE], ['bridge', 'local'])
    ax.set_title(title, loc='left'); ax.tick_params(axis='x', labelsize=8.5)
fig.text(0.01, 0.0, '"bridge lower" = share of pipelines whose bridge |a − 1| is below their local |a − 1|.', fontsize=9, color=INK2)
axs[0].legend(frameon=False, loc='upper left')
fig.suptitle('Inter-scanner agreement, bridge vs local on the same scanner pairs and runs', x=0.01, ha='left',
             fontsize=13, fontweight='bold', y=0.97)
fig.savefig(MYOUT / 'bridge_vs_local_differing.png'); plt.close(fig)

v = N['v12_2']['vendor']
order = ['Siemens vs Siemens, same site', 'Philips vs Philips', 'Philips vs Siemens', 'GE vs Philips', 'GE vs Siemens, same site']
fig, axs = plt.subplots(2, 1, figsize=(11, 8.5), sharey=True, gridspec_kw={'hspace': 0.6})
for ax, (suf, title) in zip(axs, [('', f"All {N['n_pipelines']:,} pipelines"), ('_top10', GOOD)]):
    bars(ax, [o.replace(', same site', '\n(same site)') + f"\n{v[o]['scanner_pairs']} pairs, {v[o]['subjects']} subj." for o in order],
         [[v[o]['bridge' + suf] for o in order], [v[o]['local' + suf] for o in order]], [BLUE, ORANGE], ['bridge', 'local'])
    ax.set_title(title, loc='left'); ax.tick_params(axis='x', labelsize=8.5)
axs[0].legend(frameon=False, loc='upper left')
fig.suptitle('Inter-scanner agreement by vendor pair', x=0.01, ha='left', fontsize=13, fontweight='bold', y=0.97)
fig.savefig(MYOUT / 'vendor_pairs.png'); plt.close(fig)

# #6 conversion figure from the stored conversion-v11set results, footnote without the score version
sys.path[:0] = [str(HERE / 'repo-v12/analysis'), str(HERE / 'repo-v12/figures/src')]
import followup_plots
import fig_pipeline_conversion_good as F
tmp = Path(tempfile.mkdtemp())
F.RES = HERE / 'conversion-v11set'; followup_plots.OUT = tmp
followup_plots.DATA_LABEL = ''
fig = F.make()
for t in fig.texts:
    t.set_text(t.get_text().replace(', v12.2 data', '').replace(' v12.2 data', ''))
F.save(fig, 'pipeline_conversion_good')
shutil.copy(next(tmp.glob('pipeline_conversion_good.png')), MYOUT / "pipeline_conversion_good.png")
print('done')
