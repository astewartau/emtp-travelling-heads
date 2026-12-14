#!/usr/bin/env python3
"""CLASSES252 (decision 252): only loso_differing.png and protocol_types.png from figs_extra_labels.py, with
site5-mr750 now a differing local (numbers.json / protocol_types.json written by run252.py). Writes to ./figs.
Was: copy of figs_extra.py with plain #14 inter-scanner labels when LABELS=1; figs_extra.json goes to FIGS_OUT.
Original docstring: extra figures for the EMTP meeting 30 Nov 2026, same style as figs.py / figs_snapshot.py.
  pipeline_count.png     #1  why 638 (10 Nov, emtp-travelling-heads 2ce9981 per_pipeline.csv) -> 1,356 (v12.2)
  scanner_pairs.png      #7  |a - 1| per scanner pair, intra vs inter site, same vs cross vendor (followup.json)
  orientation.png        #9  head-orientation difference vs inter-scanner |a - 1| (followup.json)
  first_run.png          #10 odd run per session + test-retest by run pair (v12.2 pair fits)
  loso_differing.png     #12 bridge vs local on the differing locals, leaving out each subject (numbers.json)
  protocol_types.png     #14 per differing-protocol type (protocol_types.json from protocol_types.py)
Numbers printed and written to figs_extra.json."""
import collections, io, json, os, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import binom, spearmanr

HERE = Path(__file__).resolve().parent
MYOUT = Path(__file__).resolve().parent / "figs"; MYOUT.mkdir(exist_ok=True)
os.environ['FIGS_OUT'] = tempfile.mkdtemp()
src = (HERE / 'figs.py').read_text().split('# 1. headline')[0]   # helpers and style only
exec(compile(src, 'figs.py', 'exec'))
PT = json.loads((HERE / 'protocol_types.json').read_text())
GOOD = f"Good pipelines ({N['good_pipelines_n']})"
NP = f"{N['n_pipelines']:,}"
import analyse as A  # all542/analyse.py: restricted to set.txt
OUTN = {}
GREY = '#9a9893'


def title(fig, s, y=1.02):
    fig.suptitle(s, x=0.01, ha='left', fontsize=13, fontweight='bold', y=y)


# ---------------------------------------------------------------- #12 leave one subject out
D = N['v12_2']['differing']
SUBJ = sorted(k.replace('different_without_', '') for k in D['all'] if k.startswith('different_without_'))
keys = [('different', f'All {len(SUBJ)} subjects\nwith a differing local')] + [(f'different_without_{s}', f'without {s}') for s in SUBJ]
fig, axs = plt.subplots(2, 1, figsize=(7.2, 6.6), sharex=True, gridspec_kw={'hspace': 0.3})
for ax, (p, t) in zip(axs, (('all', f'All {NP} pipelines'), ('top10', GOOD))):
    for i, (k, lab) in enumerate(keys):
        b, l = D[p][k]['bridge'], D[p][k]['local']
        hl = k == 'different_without_s002001'
        ax.plot([b, l], [i, i], color=GRID, lw=3, zorder=1)
        ax.scatter(b, i, s=60, color=BLUE, zorder=3, label='bridge' if i == 0 else None)
        ax.scatter(l, i, s=60, color=ORANGE, zorder=3, label='local' if i == 0 else None)
        ax.text(8.6, i - 0.08, f"bridge better in {D[p][k]['bridge_lower']} %\nof pipelines", va='center', fontsize=8.5, linespacing=0.95,
                fontweight='bold' if hl else 'normal', color=INK if hl else INK2)
    ax.set_yticks(range(len(keys)), [l for _, l in keys]); ax.invert_yaxis()
    ax.set_xlim(2, 11.4); ax.set_xticks(range(2, 10, 2)); ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
    ax.set_title(t, loc='left')
axs[1].set_xlabel('inter-scanner median |a − 1| (%), differing locals')
axs[0].legend(frameon=False, loc='lower right', fontsize=9.5, bbox_to_anchor=(1.0, 1.0), ncol=2)
title(fig, 'Differing locals: the bridge advantage\ndisappears only without s002001 (site 2 single echo)', y=1.02)
fig.savefig(MYOUT / 'loso_differing.png'); plt.close(fig)

# ---------------------------------------------------------------- #14 per protocol type
LAB = True
order = ['single_echo', 'slices_2mm', 'similar']
SHORT = {'single_echo': 'Single echo\n(site 2 ×3)', 'slices_2mm': '2 mm slices\n(site4-skyra,\nsite5-prisma,\nsite5-mr750)',
         'similar': 'Similar locals'}
fig, axs = plt.subplots(2, 2, figsize=(9, 5.6), sharey=True, gridspec_kw={'hspace': 0.55, 'wspace': 0.08, 'width_ratios': [1, 1.15]})
for r, (p, t) in enumerate((('all', f'All {NP} pipelines'), ('good', GOOD))):
    ax = axs[r, 0]
    for i, k in enumerate(order):
        x = PT[k][p]
        ax.barh(i, x['local_vs_bridge'], color=AQUA if k != 'similar' else GREY, height=0.62, zorder=2)
        ax.plot([x['rescan_floor']] * 2, [i - 0.4, i + 0.4], color=INK, lw=2.4, zorder=3)
        ax.text(x['local_vs_bridge'] + 0.25, i, f"{x['local_vs_bridge']:.1f}", va='center', fontsize=10, color=INK2)
    ax.set_xlim(0, 11); ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
    ax.set_title(f'{t}\nLocal vs bridge, same scanner', loc='left', fontsize=11)
    ax.set_xlabel('median |a − 1| (%); black line = rescan floor', fontsize=9.5)
    ax = axs[r, 1]
    for i, k in enumerate(order):
        m = PT[k][p]['inter_scanner']
        ax.barh(i - 0.18, m['bridge'], 0.34, color=BLUE, zorder=2, label='bridge' if i == 0 else None)
        ax.barh(i + 0.18, m['local'], 0.34, color=ORANGE, zorder=2, label='local' if i == 0 else None)
        ax.text(m['bridge'] + 0.2, i - 0.18, f"{m['bridge']:.1f}", va='center', fontsize=9, color=INK2)
        ax.text(m['local'] + 0.2, i + 0.18, f"{m['local']:.1f}", va='center', fontsize=9, color=INK2)
        if LAB:
            ns = m['subjects']
            ax.text(17.4, i, f"{m['scanner_pairs']} scanner pair{'s' if m['scanner_pairs'] > 1 else ''}\n{ns} subject{'s' if ns > 1 else ''}", va='center', ha='right', fontsize=9, color=INK2)
        else:
            ax.text(17.4, i, f"{m['scanner_pairs']} pair{'s' if m['scanner_pairs'] > 1 else ''}", va='center', ha='right', fontsize=9, color=INK2)
    ax.set_xlim(0, 17.5); ax.set_xticks(range(0, 16, 3)); ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
    ax.set_title('Same subject on two scanners:\nboth on bridge vs both on local' if LAB else '\nInter-scanner, bridge vs local', loc='left', fontsize=11)
    ax.set_xlabel('median |a − 1| (%), same scanner pairs and runs', fontsize=9.5)
axs[0, 0].set_yticks(range(len(order)), [SHORT[k] for k in order]); axs[0, 0].invert_yaxis()
for a in axs[:, 0]: a.tick_params(axis='y', labelsize=10, labelleft=True)
axs[0, 1].legend(frameon=False, loc='lower right', bbox_to_anchor=(1.0, 1.30), ncol=2, fontsize=9.5)
title(fig, 'Bridge vs local by type of local protocol', y=1.0)
fig.savefig(MYOUT / 'protocol_types.png'); plt.close(fig)

print('done')
