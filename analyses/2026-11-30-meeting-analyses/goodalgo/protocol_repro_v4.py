#!/usr/bin/env python3
"""EMTP meeting 30 Nov 2026, v2: one row per local protocol (11 scanners), ordered by local-vs-bridge
|a - 1| on the same scanner (median over all 543 pipelines). Same definitions as analyse.py / protocol_types.py:
per pipeline the median over pairs, then the median over pipelines (v12.2 final pair fits, $EMTP_WORK/2026-10-27-v12/final).
All = set.txt (543), good = good.txt (55, D9 by algorithm, v11 scores).
    protocol_repro_v4.py (v3 + new-since-10-Nov mark) -> protocol_repro_v2.json (next to this script) + protocol_reproducibility.png (FIGS_OUT)"""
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
# sessions acquired in October 2026, new since the 10 Nov meeting (open circles = pending in its study design figure)
NEW = {'site2-prisma': 's002001', 'site2-cimax': 's002001', 'site2-skyra': 's002001', 'site3-mr750w': 's003001',
       'site3-prisma': 's003001'}
NEWC = '#6b5bb3'   # followup_plots PURPLE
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


def classify(sc, loc, br):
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
    if cls == 'different':
        assert loc.n_echoes == 1 or r <= 0.67 or r >= 1.5, sc
    else:
        assert loc.n_echoes > 1 and 0.67 < r < 1.5, sc
    return cls, ', '.join(why) + f' ({r:.2g}× vol.)' if cls != 'similar' else ''


def per_scanner(d):
    """all 543 pipelines. Rescan: test-retest pairs on this scanner, per protocol. Between scanners: inter-scanner
    pairs involving this scanner, matched as in analyse.matched() (same pipeline, subject, scanner pair and runs
    available for both protocols), per pipeline the median over pairs, then the median over pipelines."""
    tr, isc, ip = (d[d['class'] == c] for c in ('test_retest', 'inter_scanner', 'inter_protocol'))
    assert (ip.scanner_a == ip.scanner_b).all() and (isc.subject_a == isc.subject_b).all()
    key = ['pipeline', 'subject_a', 'scanner_a', 'scanner_b', 'run_a', 'run_b']
    res = {}
    for sc in sorted(set(ip.scanner_a)):
        i = isc[isc.scanner_a.eq(sc) | isc.scanner_b.eq(sc)]
        m = A.matched(i)
        mm = i.pivot_table(index=key, columns='protocol', values='dev').dropna().reset_index()
        assert m['bridge'] == A.med(mm.rename(columns={'bridge': 'dev'})) and m['local'] == A.med(mm.rename(columns={'local': 'dev'}))
        pk = mm[key[1:]].drop_duplicates()
        # run 1 excluded (same rule as analyse.py no1 / followup.py first_run_effect: drop any pair involving run 1)
        no1 = lambda x: x[(x.run_a != 'run1') & (x.run_b != 'run1')]
        t = tr[tr.scanner_a == sc]
        m1 = A.matched(no1(i))
        mm1 = no1(i).pivot_table(index=key, columns='protocol', values='dev').dropna().reset_index()
        pk1 = mm1[key[1:]].drop_duplicates()
        res[sc] = dict(local_vs_bridge=A.med(ip[ip.scanner_a == sc]),
                       rescan_bridge=A.med(no1(t[t.protocol == 'bridge'])),
                       rescan_local=A.med(no1(t[t.protocol == 'local'])),
                       rescan_bridge_all_runs=A.med(t[t.protocol == 'bridge']),
                       rescan_local_all_runs=A.med(t[t.protocol == 'local']),
                       n_rescan_pairs_bridge_no_run1=int(no1(t[t.protocol == 'bridge']).pair.nunique()),
                       n_rescan_pairs_local_no_run1=int(no1(t[t.protocol == 'local']).pair.nunique()),
                       between_bridge=m['bridge'], between_local=m['local'],
                       between_bridge_no_run1=m1['bridge'], between_local_no_run1=m1['local'],
                       between_n_pairs_no_run1=int(len(pk1)), between_n_subjects_no_run1=int(pk1.subject_a.nunique()),
                       between_n_pairs=int(len(pk)), between_n_subjects=int(pk.subject_a.nunique()),
                       between_partners=sorted((set(pk.scanner_a) | set(pk.scanner_b)) - {sc}),
                       between_n_pipelines=int(mm.pipeline.nunique()),
                       n_rescan_pairs_bridge=int(tr[(tr.scanner_a == sc) & (tr.protocol == 'bridge')].pair.nunique()),
                       n_rescan_pairs_local=int(tr[(tr.scanner_a == sc) & (tr.protocol == 'local')].pair.nunique()),
                       n_pipelines=int(ip[ip.scanner_a == sc].pipeline.nunique()))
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
    check_types(d, good)
    res = per_scanner(d)
    old = {r['scanner']: r['all'] for r in json.loads((HERE / 'protocol_repro.json').read_text())['rows']}
    ov = protocols()
    rows = []
    for sc, r in res.items():
        assert r['local_vs_bridge'] == old[sc]['local_vs_bridge'], sc   # same green value as v1
        assert r['rescan_bridge_all_runs'] == old[sc]['test_retest_bridge'] and r['rescan_local_all_runs'] == old[sc]['test_retest_local'], sc
        loc, br = ov.loc[(sc, 'local')], ov.loc[(sc, 'bridge')]
        cls, why = classify(sc, loc, br)
        te = f'{loc.te_first_ms:.3g}–{loc.te_last_ms:.3g}' if loc.n_echoes > 1 else f'{loc.te_first_ms:g}'
        vx = f'{round(loc.voxel_x_mm, 2):g}'
        rows.append(dict(scanner=sc, model=model_name(loc.manufacturer, loc.model), echoes=int(loc.n_echoes), te=te,
                         voxel=f'{vx} × {vx} × {round(loc.voxel_z_mm, 2):g}', cls=cls, why=why,
                         subjects=loc.subjects, **r))
    rows.sort(key=lambda x: x['local_vs_bridge'])
    for x in rows:   # these scanners hold only the new session
        assert x['scanner'] not in NEW or x['subjects'] == [NEW[x['scanner']]], x['scanner']
    spread = {k: [min(x[k] for x in rows), max(x[k] for x in rows)]
              for k in ('local_vs_bridge', 'rescan_bridge', 'rescan_local', 'between_bridge', 'between_local',
                        'rescan_bridge_all_runs', 'rescan_local_all_runs', 'between_bridge_no_run1', 'between_local_no_run1')}
    for k in ('rescan_bridge', 'rescan_local', 'between_bridge', 'between_local', 'rescan_bridge_all_runs',
              'rescan_local_all_runs', 'between_bridge_no_run1', 'between_local_no_run1'):
        spread[k + '_median_over_scanners'] = round(float(np.median([x[k] for x in rows])), 1)
    for p, suf in (('rescan', ''), ('between', ''), ('rescan', '_all_runs'), ('between', '_no_run1')):
        spread[f'{p}{suf}_n_scanners_local_above_bridge'] = int(sum(x[f'{p}_local{suf}'] > x[f'{p}_bridge{suf}'] for x in rows))
    (HERE / 'protocol_repro_v2.json').write_text(json.dumps(dict(rows=rows, spread=spread), indent=1))
    print(f"{'scanner':14s} {'class':10s} lvb  | rescan(no run1) B/L | rescan(all) B/L | between(all) B/L | between(no run1) B/L | pairs/subj")
    for x in rows:
        print(f"{x['scanner']:14s} {x['cls']:10s} {x['local_vs_bridge']:4.1f} | {x['rescan_bridge']:4.1f} {x['rescan_local']:4.1f} | "
              f"{x['rescan_bridge_all_runs']:4.1f} {x['rescan_local_all_runs']:4.1f} | "
              f"{x['between_bridge']:4.1f} {x['between_local']:4.1f} | {x['between_bridge_no_run1']:4.1f} {x['between_local_no_run1']:4.1f} | "
              f"{x['between_n_pairs']}/{x['between_n_subjects']} (no run1 {x['between_n_pairs_no_run1']}/{x['between_n_subjects_no_run1']}) "
              f"| rescan pairs B {x['n_rescan_pairs_bridge_no_run1']}/{x['n_rescan_pairs_bridge']} L {x['n_rescan_pairs_local_no_run1']}/{x['n_rescan_pairs_local']}")
    print(json.dumps(spread))
    plot(rows)


def plot(rows):
    n = len(rows)
    fig = plt.figure(figsize=(14, 0.62 * n + 2.0))
    axt = fig.add_subplot(111); axt.axis('off')
    axt.set_ylim(n - 0.5, -0.5)
    cols = [(0.0, 'Scanner (subjects)'), (0.19, 'Model'), (0.40, 'Echoes'), (0.47, 'TE (ms)'), (0.565, 'Voxel (mm)'),
            (0.70, 'Class'), (1.0, 'Local vs bridge,\nsame scanner (%)')]
    axt.set_xlim(0, 1)
    for x, h in cols:
        axt.text(x, -0.85, h, fontsize=10, weight='bold', color=INK, va='center', linespacing=1.0,
                 ha='right' if x > 0.9 else 'left')
    for i, r in enumerate(rows):
        if i % 2 == 0:
            axt.axhspan(i - 0.5, i + 0.5, color='#f4f3f0', zorder=0, lw=0)
        s = r['subjects']
        subj = ', '.join(s) if len(s) <= 2 else f"{len(s)} subjects: {', '.join(s[:2])},\n{', '.join(s[2:])}"
        t = axt.text(0.0, i - 0.12, r['scanner'], fontsize=10.5, weight='bold', color=INK, va='center')
        if r['scanner'] in NEW:
            axt.annotate('★ NEW', xy=(1, 0.5), xycoords=t, xytext=(4, 0), textcoords='offset points',
                         fontsize=8.5, color=NEWC, va='center', weight='bold')
        axt.text(0.0, i + 0.2, subj, fontsize=7.5 if len(s) > 2 else 8.5, color=INK2, va='center', linespacing=0.95)
        axt.text(0.19, i, f"{r['model']}, {FIELD}", fontsize=9, color=INK, va='center')
        axt.text(0.415, i, str(r['echoes']), fontsize=9.5, color=INK, va='center')
        axt.text(0.47, i, r['te'], fontsize=9.5, color=INK, va='center')
        axt.text(0.565, i, r['voxel'], fontsize=9.5, color=INK, va='center')
        c = {'different': INK, 'borderline': INK2, 'similar': GREY}[r['cls']]
        axt.text(0.70, i - (0.14 if r['why'] else 0), r['cls'], fontsize=9.5, color=c, va='center',
                 weight='bold' if r['cls'] == 'different' else 'normal')
        if r['why']:
            axt.text(0.70, i + 0.2, r['why'], fontsize=8, color=c, va='center')
        axt.text(0.975, i, f"{r['local_vs_bridge']:.1f}", fontsize=10.5, color=INK, va='center', ha='right', weight='bold')
    fig.suptitle('Local protocols ordered by how closely they reproduce the bridge on the same scanner\n'
                 'Local vs bridge |a − 1|, median over all 543 pipelines (lowest at top)',
                 x=0.125, ha='left', fontsize=13, fontweight='bold', y=1.04)
    fig.text(0.125, 0.06, "A local counts as different if it is single echo or its voxel volume is ≤ 0.67× or ≥ 1.5× the bridge's. "
             "All bridges: 5 echoes, TE 5–29 ms, 1 mm isotropic.\nPer pipeline the median |a − 1| over that scanner's local-vs-bridge pairs, then the median over the 543 pipelines.",
             fontsize=8.5, color=INK2, va='top')
    fig.text(0.125, 0.012, '★ new since 10 Nov (sessions acquired in October)', fontsize=8.5, color=NEWC, va='top',
             weight='bold')
    fig.savefig(OUT / 'protocol_reproducibility.png'); plt.close(fig)


if __name__ == '__main__':
    main()
