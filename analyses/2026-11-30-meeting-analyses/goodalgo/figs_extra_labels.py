#!/usr/bin/env python3
"""copy of figs_extra.py with plain #14 inter-scanner labels when LABELS=1; figs_extra.json goes to FIGS_OUT.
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
MYOUT = Path(os.environ.get("FIGS_OUT", str(Path.home() / "onedrive/research/projects/travelling-heads/2026-11-30-meeting/figures")))
os.environ['FIGS_OUT'] = tempfile.mkdtemp()
src = (HERE / 'figs.py').read_text().split('# 1. headline')[0]   # helpers and style only
exec(compile(src, 'figs.py', 'exec'))
FU = json.loads((HERE / 'repo-v12/results/followup/followup.json').read_text())
PT = json.loads((HERE / 'protocol_types.json').read_text())
GOOD = f"Good pipelines ({N['good_pipelines_n']})"
NP = f"{N['n_pipelines']:,}"
import analyse as A  # all542/analyse.py: restricted to set.txt
OUTN = {}
GREY = '#9a9893'


def title(fig, s, y=1.02):
    fig.suptitle(s, x=0.01, ha='left', fontsize=13, fontweight='bold', y=y)


# ---------------------------------------------------------------- #7 scanner pairs
sp = FU['issue_7_8_scanner_relation']['scanner_pairs_median_abs_slope_dev_pct']
VEND = lambda v: len(set(v.split(' vs '))) == 1
rows = sorted(sp.items(), key=lambda kv: (kv[1]['site_relation'] != 'intra_site', not VEND(kv[1]['vendors']), kv[1]['bridge']))
fig, ax = plt.subplots(figsize=(7.6, 7.2))
Y = [i if v['site_relation'] == 'intra_site' else i + 1 for i, (k, v) in enumerate(rows)]
for i, (k, v) in zip(Y, rows):
    ax.plot([v['bridge'], v['local']], [i, i], color=GRID, lw=3, zorder=1)
    ax.scatter(v['bridge'], i, s=55, color=BLUE, zorder=3, label='bridge' if i == 0 else None)
    ax.scatter(v['local'], i, s=55, color=ORANGE, zorder=3, label='local' if i == 0 else None)
    ax.text(12.7, i, f"{v['vendors'].replace(' vs ', '–')}, {v['subjects']}", va='center', fontsize=8.5,
            color=INK if VEND(v['vendors']) else INK2, fontweight='bold' if VEND(v['vendors']) else 'normal')
labs = [k.replace('|', ' vs ') for k, _ in rows]
ax.set_yticks(Y, labs, fontsize=9); ax.invert_yaxis()
nintra = sum(v['site_relation'] == 'intra_site' for _, v in rows)
ax.axhline(nintra, color=INK2, lw=0.8, ls='--')
sr = FU['issue_7_8_scanner_relation']['site_relation']
ax.text(0.2, -0.75, f"Intra-site ({nintra} pairs): bridge {sr['intra_site']['bridge']['median']:.1f} / local {sr['intra_site']['local']['median']:.1f} %",
        fontsize=9.5, fontweight='bold', va='bottom')
ax.text(0.2, nintra + 0.35, f"Inter-site ({len(rows) - nintra} pairs): bridge {sr['inter_site']['bridge']['median']:.1f} / local {sr['inter_site']['local']['median']:.1f} %",
        fontsize=9.5, fontweight='bold', va='top')
ax.set_xlim(0, 12.5); ax.set_xlabel(f'inter-scanner |a − 1| (%), median over {NP} pipelines')
ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
ax.legend(frameon=False, loc='upper right', fontsize=9)
ax.text(12.7, -0.9, 'vendors, subject(s); same vendor in bold', fontsize=8.5, color=INK2)
title(fig, 'Inter-scanner agreement per scanner pair', y=0.99)
fig.savefig(MYOUT / 'scanner_pairs.png'); plt.close(fig)

# ---------------------------------------------------------------- #9 orientation
rp = FU['issue_9_repositioning']
pts = pd.DataFrame([dict(k=k, **v) for k, v in rp['inter_scanner_by_session_pair'].items()])
pts['protocol'] = pts.k.str.split().str[-1]
pts['isge'] = pts.k.str.contains('mr750')
fig, ax = plt.subplots(figsize=(7, 6))
for prot, c in (('bridge', BLUE), ('local', ORANGE)):
    q = pts[pts.protocol == prot]
    ax.scatter(q.b0_angle_deg[~q.isge], q.abs_slope_dev_pct[~q.isge], s=55, color=c, zorder=3, label=f'{prot}, inter-scanner')
    ax.scatter(q.b0_angle_deg[q.isge], q.abs_slope_dev_pct[q.isge], s=55, facecolor='white', edgecolor=c, lw=2, zorder=3,
               label=f'{prot}, pair with a GE scanner')
tt = rp['test_retest']
for prot, c, tr in (('bridge', BLUE, N['v12_2']['test_retest']['bridge']['median_dev']), ('local', ORANGE, N['v12_2']['test_retest']['local']['median_dev'])):
    a = tt[prot]['b0_angle_deg']
    ax.errorbar(a['median'], tr, xerr=[[a['median'] - a['p25']], [a['p75'] - a['median']]], fmt='D', ms=6, color=c,
                mec=INK, zorder=4, capsize=3)
ax.annotate('rescans within a session\n(median, IQR of angle)', (0.9, 2.2), (2.5, 0.6), fontsize=8.5, color=INK2,
            arrowprops=dict(arrowstyle='-', color=INK2, lw=0.8))
rho = rp['inter_scanner_session_level_spearman_rho']
ax.text(0.01, 0.97, f"session-level Spearman ρ: bridge {rho['bridge']:+.2f}, local {rho['local']:+.2f}", transform=ax.transAxes,
        ha='left', va='top', fontsize=9.5)
ax.set_xlim(0, 16); ax.set_ylim(0, 13.5)
ax.set_xlabel('head orientation difference to B0 between the two scans (°)')
ax.set_ylabel('|a − 1| (%), median over pipelines')
ax.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
ax.legend(frameon=False, fontsize=9, loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=2)
title(fig, 'Head orientation vs agreement\n(first 72 acquisitions, 8 inter-scanner session pairs)', y=1.02)
fig.savefig(MYOUT / 'orientation.png'); plt.close(fig)

# ---------------------------------------------------------------- #10 first run
sys.path.insert(0, str(HERE))
d = A.load(A.V12)
tr = d[d['class'] == 'test_retest'].copy()
tr['rp'] = ['–'.join(sorted([a, b])).replace('run', 'run ') for a, b in zip(tr.run_a, tr.run_b)]
byrp = (tr.groupby(['protocol', 'rp', 'pipeline']).dev.median().groupby(['protocol', 'rp']).median() * 100).round(1)
ses = tr.groupby(['protocol', 'subject_a', 'scanner_a', 'rp', 'pipeline']).dev.median() \
        .groupby(['protocol', 'subject_a', 'scanner_a', 'rp']).median().unstack()
def oddrun(r):
    a, b, c = r['run 1–run 2'], r['run 1–run 3'], r['run 2–run 3']
    return 'run 1' if (a > c and b > c) else ('run 2' if (a > b and c > b) else 'run 3')
ses['odd'] = ses.apply(oddrun, axis=1)
odd = ses.groupby('protocol').odd.value_counts().unstack().fillna(0).astype(int)
nses = int(odd.loc['bridge'].sum())
assert odd.loc['bridge', 'run 1'] == FU['issue_10_first_run']['odd_run_per_session']['bridge']['run1']
p_b = binom.sf(odd.loc['bridge', 'run 1'] - 1, nses, 1 / 3); p_l = binom.sf(odd.loc['local', 'run 1'] - 1, nses, 1 / 3)
fr = FU['issue_10_first_run']
OUTN['first_run'] = dict(odd=odd.to_dict('index'), sessions=nses, p_bridge=round(float(p_b), 3), p_local=round(float(p_l), 2),
                         by_run_pair={f'{a} {b}': v for (a, b), v in byrp.items()})
print(OUTN['first_run'])
fig = plt.figure(figsize=(9, 7.6)); gs = fig.add_gridspec(2, 2, hspace=0.55, wspace=0.32, height_ratios=[1.3, 1])
axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
ax = axs[0]
runs = ['run 1', 'run 2', 'run 3']
bars(ax, runs, [[odd.loc['bridge', r] for r in runs], [odd.loc['local', r] for r in runs]], [BLUE, ORANGE],
     ['bridge', 'local'], fmt='{:d}', ylabel=f'sessions (of {nses})')
ax.axhline(nses / 3, color=INK2, ls='--', lw=1); ax.text(2.45, nses / 3 + 0.2, 'chance', ha='right', fontsize=8.5, color=INK2)
ax.set_title(f'A. Odd run per session\nbridge run 1: p = {p_b:.3f}; local: p = {p_l:.2f}', loc='left', fontsize=10.5)
ax.legend(frameon=False, loc='upper right', fontsize=9)
ax = axs[1]
rps = ['run 1–run 2', 'run 1–run 3', 'run 2–run 3']
bars(ax, [r.replace('–', '–\n') for r in rps], [[byrp['bridge', r] for r in rps], [byrp['local', r] for r in rps]], [BLUE, ORANGE], ['bridge', 'local'],
     ylabel='test-retest |a − 1| (%)', fmt='{:.1f}')
ax.set_ylim(0, 3.3); ax.set_title('B. Test-retest by run pair\n(bridge pairs with run 1 are noisier)', loc='left', fontsize=10.5)
ax = axs[2]
labs = [('test_retest', 'Test-retest'), ('inter_scanner', 'Inter-scanner')]
for j, (k, lab) in enumerate(labs):
    for i, (prot, c) in enumerate((('bridge', BLUE), ('local', ORANGE))):
        for m, (key, mk) in enumerate((('all_pairs_pct', 'o'), ('pairs_without_run1_pct', 's'))):
            v = fr[k][prot][key]['median']
            x = j * 1.0 + (i - 0.5) * 0.36 + (m - 0.5) * 0.14
            ax.scatter(x, v, s=45, marker=mk, color=c if m == 0 else 'white', edgecolor=c, lw=1.8, zorder=3)
            ax.text(x, v + 0.25, f'{v:.1f}', ha='center', fontsize=8, color=INK2)
ax.set_xticks([0, 1], [l for _, l in labs]); ax.set_ylim(0, 7.5); ax.set_ylabel('median |a − 1| (%)')
ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
ax.scatter([], [], marker='o', color=INK2, label='all pairs'); ax.scatter([], [], marker='s', facecolor='white', edgecolor=INK2, label='without run 1')
ax.legend(frameon=False, fontsize=8.5, loc='upper left')
ax.set_title('C. Dropping run 1 lowers bridge test-retest to the local level; inter-scanner barely changes', loc='left', fontsize=10.5)
title(fig, f'First-run effect: bridge run 1 is the odd run in {odd.loc["bridge", "run 1"]} of {nses} sessions (chance ≈ {nses / 3:.1f})', y=0.98)
fig.savefig(MYOUT / 'first_run.png'); plt.close(fig)

# ---------------------------------------------------------------- #12 leave one subject out
D = N['v12_2']['differing']
keys = [('different', 'All 4 subjects\nwith a differing local')] + [(f'different_without_{s}', f'without {s}') for s in ('s002001', 's004001', 's005001', 's005002')]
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
LAB = os.environ.get('LABELS') == '1'
order = ['single_echo', 'aniso', 'highres', 'borderline', 'similar']
SHORT = {'single_echo': 'Single echo\n(site 2 ×3)', 'aniso': '2 mm slices\n(site4-skyra)', 'highres': '0.75 mm, 8 echoes\n(site5-prisma)',
         'borderline': 'Borderline\n(site5-mr750)', 'similar': 'Similar locals'}
fig, axs = plt.subplots(2, 2, figsize=(9, 7.4), sharey=True, gridspec_kw={'hspace': 0.55, 'wspace': 0.08, 'width_ratios': [1, 1.15]})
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
axs[0, 1].legend(frameon=False, loc='lower right', bbox_to_anchor=(1.0, 1.12), ncol=2, fontsize=9.5)
title(fig, 'Bridge vs local by type of local protocol', y=1.0)
fig.savefig(MYOUT / 'protocol_types.png'); plt.close(fig)

(MYOUT / 'figs_extra.json').write_text(json.dumps(OUTN, indent=1, default=int))
print('done')
