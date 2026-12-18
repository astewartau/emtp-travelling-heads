#!/usr/bin/env python3
"""EMTP meeting 30 Nov 2026, #15: one row per local protocol (11 scanners), ordered by local-vs-bridge
|a - 1| on the same scanner (median over all 543 pipelines). Same definitions as analyse.py / protocol_types.py:
per pipeline the median over pairs, then the median over pipelines (v12.2 final pair fits, $EMTP_WORK/2026-10-27-v12/final).
All = set.txt (543), good = good.txt (55, D9 by algorithm, v11 scores).
    protocol_repro.py -> protocol_repro.json (next to this script) + protocol_reproducibility.png (FIGS_OUT)"""
import json, os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import analyse as A
import protocol_types as PTY

HERE = Path(__file__).resolve().parent
OUT = Path(os.environ.get("FIGS_OUT", str(Path.home() / "onedrive/research/projects/travelling-heads/2026-11-30-meeting/figures")))
BLUE, ORANGE, AQUA = '#2a78d6', '#eb6834', '#1baf7a'   # figs.py palette
INK, INK2, GRID, GREY = '#0b0b0b', '#52514e', '#e4e3df', '#9a9893'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlesize': 12, 'axes.titleweight': 'bold', 'figure.dpi': 150, 'savefig.dpi': 200,
                     'savefig.bbox': 'tight'})
BORDER = ['site5-mr750']
FIELD = '3 T'   # every EMTP scanner is 3 T (QSM-CI scanner labels)


def protocols():
    p = pd.read_csv(HERE / 'repo-v12/data/protocols.csv')
    parts = p.acquisition.str.split('-')
    p['subject'], p['scanner'], p['protocol'] = parts.str[0], parts.str[1] + '-' + parts.str[2], parts.str[3]
    g = p.groupby(['scanner', 'protocol'])
    ov = g[['manufacturer', 'model', 'n_echoes', 'te_first_ms', 'te_last_ms', 'voxel_x_mm', 'voxel_y_mm', 'voxel_z_mm']].first()
    ov['subjects'] = g.subject.agg(lambda s: sorted(set(s)))
    ov['vol'] = ov.voxel_x_mm * ov.voxel_y_mm * ov.voxel_z_mm
    return ov


def model_name(man, m):
    m = m.replace('MAGNETOM ', '').replace('_fit', ' Fit').replace(' fit', ' Fit').replace('DISCOVERY', 'Discovery')
    return f'{man} {m}'


def d8(sc, loc, br):
    r = loc.vol / br.vol
    why = []
    if loc.n_echoes == 1:
        why.append('single echo')
    iso = abs(loc.voxel_z_mm - loc.voxel_x_mm) < 0.01
    if loc.voxel_z_mm > br.voxel_z_mm:
        why.append(f'{loc.voxel_z_mm:g} mm slices')
    elif loc.voxel_x_mm < br.voxel_x_mm:
        why.append(f'{round(loc.voxel_x_mm, 2):g} mm' + ('' if iso else ' in-plane'))
    if loc.n_echoes > br.n_echoes + 1:
        why.append(f'{loc.n_echoes} echoes')
    cls = 'different' if sc in A.DIFFERENT else 'borderline' if sc in BORDER else 'similar'
    if cls == 'different':   # D8 rule, from the protocol table
        assert loc.n_echoes == 1 or r <= 0.67 or r >= 1.5, sc
    else:
        assert loc.n_echoes > 1 and 0.67 < r < 1.5, sc
    return cls, ', '.join(why) + f' ({r:.2g}× vol.)' if cls != 'similar' else ''


def per_scanner(d, good):
    tr, isc, ip = (d[d['class'] == c] for c in ('test_retest', 'inter_scanner', 'inter_protocol'))
    assert (ip.scanner_a == ip.scanner_b).all()
    res = {}
    for sc in sorted(set(ip.scanner_a)):
        r = {}
        for pname, sel in (('all', None), ('good', good)):
            f = (lambda x: x) if sel is None else (lambda x: x[x.pipeline.isin(sel)])
            il = f(isc[(isc.scanner_a.eq(sc) | isc.scanner_b.eq(sc)) & (isc.protocol == 'local')])
            ib = f(isc[(isc.scanner_a.eq(sc) | isc.scanner_b.eq(sc)) & (isc.protocol == 'bridge')])
            r[pname] = dict(local_vs_bridge=A.med(f(ip[ip.scanner_a == sc])),
                            test_retest_local=A.med(f(tr[(tr.scanner_a == sc) & (tr.protocol == 'local')])),
                            test_retest_bridge=A.med(f(tr[(tr.scanner_a == sc) & (tr.protocol == 'bridge')])),
                            inter_scanner_local=A.med(il), inter_scanner_bridge=A.med(ib),
                            inter_scanner_partners=sorted(set(il.scanner_a) | set(il.scanner_b) - {sc}),
                            n_pipelines=int(f(ip[ip.scanner_a == sc]).pipeline.nunique()))
        res[sc] = r
    return res


def check_types(d, good):
    """pooled per-type values from the same filters must equal protocol_types.json"""
    PT = json.loads((HERE / 'protocol_types.json').read_text())
    re = PTY.compute(d, good)
    for k in PT:
        for p in ('all', 'good'):
            for m in ('local_vs_bridge', 'rescan_floor_bridge', 'rescan_floor_local'):
                assert re[k][p][m] == PT[k][p][m], (k, p, m, re[k][p][m], PT[k][p][m])
            assert re[k][p]['inter_scanner'] == PT[k][p]['inter_scanner'], k
    return {k: {p: PT[k][p]['local_vs_bridge'] for p in ('all', 'good')} for k in PT}


def main():
    d = A.load(A.V12)
    good = sorted((HERE / 'good.txt').read_text().split())
    assert d.pipeline.nunique() == 543 and len(good) == 55 and set(good) <= set(d.pipeline)
    types = check_types(d, good)
    res = per_scanner(d, good)
    ov = protocols()
    rows = []
    for sc, r in res.items():
        loc, br = ov.loc[(sc, 'local')], ov.loc[(sc, 'bridge')]
        cls, why = d8(sc, loc, br)
        te = f'{loc.te_first_ms:.3g}–{loc.te_last_ms:.3g}' if loc.n_echoes > 1 else f'{loc.te_first_ms:g}'
        vx = f'{round(loc.voxel_x_mm, 2):g}'
        rows.append(dict(scanner=sc, model=model_name(loc.manufacturer, loc.model), echoes=int(loc.n_echoes), te=te,
                         voxel=f'{vx} × {vx} × {round(loc.voxel_z_mm, 2):g}', d8=cls, why=why,
                         subjects=loc.subjects, **r))
    rows.sort(key=lambda x: (x['all']['local_vs_bridge'], x['good']['local_vs_bridge']))
    (HERE / 'protocol_repro.json').write_text(json.dumps(dict(rows=rows, types_checked=types), indent=1))
    for x in rows:
        a, g = x['all'], x['good']
        print(f"{x['scanner']:14s} {x['d8']:10s} lvb {a['local_vs_bridge']:5.1f}/{g['local_vs_bridge']:5.1f} "
              f"trL {a['test_retest_local']:4.1f}/{g['test_retest_local']:4.1f} trB {a['test_retest_bridge']:4.1f}/{g['test_retest_bridge']:4.1f} "
              f"iscL {a['inter_scanner_local']:4.1f}/{g['inter_scanner_local']:4.1f} iscB {a['inter_scanner_bridge']:4.1f}/{g['inter_scanner_bridge']:4.1f} "
              f"partners {len(a['inter_scanner_partners'])} subj {','.join(x['subjects'])} | {x['why']}")
    plot(rows)


def plot(rows):
    n = len(rows)
    fig = plt.figure(figsize=(17.5, 0.62 * n + 2.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[3.1, 1.5], wspace=0.06)
    axt = fig.add_subplot(gs[0]); axt.axis('off')
    axs = [fig.add_subplot(gs[1])]
    for a in [axt] + axs:
        a.set_ylim(n - 0.5, -0.5)
    # text table
    cols = [(0.0, 'Scanner (subjects)'), (0.235, 'Model'), (0.445, 'Echoes'), (0.52, 'TE (ms)'), (0.61, 'Voxel (mm)'),
            (0.75, 'Class (local vs bridge)')]
    axt.set_xlim(0, 1)
    for x, h in cols:
        axt.text(x, -0.85, h, fontsize=10, weight='bold', color=INK, va='center')
    for i, r in enumerate(rows):
        if i % 2 == 0:
            for a in [axt] + axs:
                a.axhspan(i - 0.5, i + 0.5, color='#f4f3f0', zorder=0, lw=0)
        s = r['subjects']
        subj = ', '.join(s) if len(s) <= 2 else f"{len(s)} subjects: {', '.join(s[:2])},\n{', '.join(s[2:])}"
        axt.text(0.0, i - 0.12, r['scanner'], fontsize=10.5, weight='bold', color=INK, va='center')
        axt.text(0.0, i + 0.2, subj, fontsize=7.5 if len(s) > 2 else 8.5, color=INK2, va='center', linespacing=0.95)
        axt.text(0.235, i, f"{r['model']}, {FIELD}", fontsize=9, color=INK, va='center')
        axt.text(0.465, i, str(r['echoes']), fontsize=9.5, color=INK, va='center')
        axt.text(0.52, i, r['te'], fontsize=9.5, color=INK, va='center')
        axt.text(0.61, i, r['voxel'], fontsize=9.5, color=INK, va='center')
        c = {'different': INK, 'borderline': INK2, 'similar': GREY}[r['d8']]
        axt.text(0.75, i - (0.14 if r['why'] else 0), r['d8'], fontsize=9.5, color=c, va='center',
                 weight='bold' if r['d8'] == 'different' else 'normal')
        if r['why']:
            axt.text(0.75, i + 0.2, r['why'], fontsize=8, color=c, va='center')
    # dots
    M = [('local_vs_bridge', 'local vs bridge, same scanner', AQUA, 'o', 95, True),
         ('test_retest_local', 'local test-retest', ORANGE, 'o', 50, False),
         ('test_retest_bridge', 'bridge test-retest (same scanner)', BLUE, 'o', 50, False),
         ('inter_scanner_local', "local inter-scanner (this scanner's pairs)", ORANGE, 'D', 45, True)]
    xmax = max(max(r[p][k] for k, *_ in M) for r in rows for p in ('all',))
    xlim = (0, np.ceil(xmax / 2) * 2 + 2.4)
    for ax, p, t in ((axs[0], 'all', 'All 543 pipelines'),):
        for i, r in enumerate(rows):
            v = [r[p][k] for k, *_ in M]
            ax.plot([min(v), max(v)], [i, i], color=GRID, lw=2.2, zorder=1)
            for k, lab, col, mk, s, fill in M:
                ax.scatter(r[p][k], i, s=s, marker=mk, zorder=3 if k != 'local_vs_bridge' else 4,
                           facecolor=col if fill else 'white', edgecolor=col, linewidth=1.6,
                           label=lab if i == 0 else None)
            ax.text(r[p]['local_vs_bridge'], i - 0.34, f"{r[p]['local_vs_bridge']:.1f}", ha='center', va='center',
                    fontsize=8.5, color=INK, weight='bold', zorder=5)
        ax.set_xlim(*xlim); ax.set_yticks([]); ax.set_xticks(np.arange(0, xlim[1], 2))
        ax.spines['left'].set_visible(False)
        ax.xaxis.grid(True, color=GRID, zorder=0); ax.set_axisbelow(True)
        ax.set_title(t, loc='left', fontsize=11, pad=8)
        ax.set_xlabel('|a − 1| (%), median over pipelines', fontsize=9.5)
    axs[0].legend(frameon=False, loc='lower left', bbox_to_anchor=(0.0, 1.07), ncol=2, fontsize=9.5,
                  handletextpad=0.3, columnspacing=1.3)
    fig.suptitle('Local protocols ordered by how closely they reproduce the bridge on the same scanner\n'
                 'Sort key: local vs bridge |a − 1|, median over all 543 pipelines (lowest, most reproducible, at top)',
                 x=0.125, ha='left', fontsize=13, fontweight='bold', y=1.06)
    fig.text(0.125, 0.04, "A local counts as different if it is single echo or its voxel volume is ≤ 0.67× or ≥ 1.5× the "
             "bridge's. All bridges: 5 echoes, TE 5–29 ms, 1 mm isotropic. Inter-scanner: local-protocol pairs between this "
             "scanner and every other scanner\nthe same subject visited. Per pipeline the median over pairs, then the median "
             "over pipelines. Label = local vs bridge value.", fontsize=8.5, color=INK2, va='top')
    fig.savefig(OUT / 'protocol_reproducibility.png'); plt.close(fig)


if __name__ == '__main__':
    main()
