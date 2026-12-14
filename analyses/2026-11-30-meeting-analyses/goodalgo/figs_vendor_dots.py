#!/usr/bin/env python3
"""EMTP meeting 30 Nov 2026, #8 vendor_pairs.png with one dot per scanner pair (copy of the vendor section
of figs_snapshot.py; same data and helpers). Dot = that scanner pair's |a - 1|: per pipeline the median over the
pair's comparisons (subjects, runs), then the median over the panel's pipelines. Line = the slide statistic from
numbers.json (per pipeline the median over the group's pairs, then the median over pipelines); recomputed here
and asserted equal. Writes vendor_pairs.png and vendor_dots.json to FIGS_OUT."""
import json, os, sys, tempfile
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = Path(__file__).resolve().parent
MYOUT = Path(os.environ["FIGS_OUT"])
os.environ['FIGS_OUT'] = tempfile.mkdtemp()
src = (HERE / 'figs.py').read_text().split('# 1. headline')[0]
exec(compile(src, 'figs.py', 'exec'))
sys.path.insert(0, str(HERE))
import analyse as A

d = A.load(A.V12)
good = A.top10(A.V11_ALGO)
assert len(good) == N['good_pipelines_n'] == 55 and d.pipeline.nunique() == N['n_pipelines'] == 543
isc = d[d['class'] == 'inter_scanner'].copy()
isc['vendor'] = isc.apply(A.vendor_group, axis=1)
v = N['v12_2']['vendor']
order = ['Siemens vs Siemens, same site', 'Philips vs Philips', 'Philips vs Siemens', 'GE vs Philips', 'GE vs Siemens, same site']
GOOD = f"Good pipelines: top 10 % by simulation XSIM ({N['good_pipelines_n']} pipelines)"

res = {}
fig, axs = plt.subplots(2, 1, figsize=(12, 9), sharey=True, gridspec_kw={'hspace': 0.62})
for ax, (suf, pname, title) in zip(axs, [('', 'all', f"All {N['n_pipelines']:,} pipelines"), ('_top10', 'good', GOOD)]):
    sub = isc if pname == 'all' else isc[isc.pipeline.isin(good)]
    res[pname] = {}
    for gi, g in enumerate(order):
        h = sub[sub.vendor == g]
        res[pname][g] = {}
        for pi, (prot, col) in enumerate([('bridge', BLUE), ('local', ORANGE)]):
            hp = h[h.protocol == prot]
            stat = A.med(hp)
            assert stat == v[g][prot + suf], (pname, g, prot, stat, v[g][prot + suf])
            per = hp.groupby(['scanner_a', 'scanner_b', 'pipeline']).dev.median().groupby(['scanner_a', 'scanner_b']).median() * 100
            dots_med = round(float(per.median()), 1)
            res[pname][g][prot] = dict(slide=stat, dot_median=dots_med, dots={f'{a} – {b}': round(float(x), 2) for (a, b), x in per.items()})
            xc = gi + (-0.18 if pi == 0 else 0.18)
            vals = np.sort(per.values)
            n = len(vals)
            xs = xc + (np.linspace(-0.09, 0.09, n) if n > 1 else np.zeros(1))
            ax.scatter(xs, vals, s=46, color=col, edgecolor='white', linewidth=1.2, zorder=3,
                       label=(prot if gi == 0 else None))
            ax.plot([xc - 0.13, xc + 0.13], [stat, stat], color=INK, lw=2.2, solid_capstyle='butt', zorder=4)
            ax.text(xc + 0.15, stat, f'{stat:.1f}', va='center', ha='left', fontsize=8.5, color=INK2)
    ax.set_xticks(range(len(order)), [(o.replace(', same site', '\n(same site)') if 'same site' in o else o + '\n') +
                  f"\n{v[o]['scanner_pairs']} scanner pair{'s' if v[o]['scanner_pairs'] > 1 else ''} / "
                  f"{v[o]['subjects']} subject{'s' if v[o]['subjects'] > 1 else ''}" for o in order])
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_ylabel('median |a − 1| (%)'); ax.set_ylim(0, 13)
    ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
    ax.set_title(title, loc='left'); ax.tick_params(axis='x', labelsize=8.5)
h0 = axs[0].plot([], [], color=INK, lw=2.2, label='group median (slide value)')[0]
axs[0].legend(frameon=False, loc='lower right', bbox_to_anchor=(1, 1.0), ncol=3, fontsize=9)
fig.text(0.01, 0.0, 'Dot: one scanner pair, median over the panel\'s pipelines of that pair\'s |a − 1|. '
         'Line: per pipeline the median over the group\'s pairs, then the median over pipelines.', fontsize=9, color=INK2)
fig.suptitle('Inter-scanner agreement by vendor pair', x=0.01, ha='left', fontsize=13, fontweight='bold', y=0.97)
fig.savefig(MYOUT / 'vendor_pairs.png'); plt.close(fig)
(MYOUT / 'vendor_dots.json').write_text(json.dumps(res, indent=1, ensure_ascii=False))
for p in res:
    for g in order:
        print(p, g, {k: (x['slide'], x['dot_median'], len(x['dots'])) for k, x in res[p][g].items()})
