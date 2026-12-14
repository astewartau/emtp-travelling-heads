#!/usr/bin/env python3
"""EMTP decision 252 (1 Dec 2026). Reruns the "bridge vs local on the differing local protocols" analysis
(#12 / #14) with the corrected classes: site5-mr750 moves from borderline to different. Same data (v12.2 final pair
fits), same pipeline sets (all 543 in set.txt, good 55 = good.txt, toolbox-6) and same definitions as goodalgo/
(analyse.py / protocol_types.py / toolbox/analyse_toolbox.py, copied here). The old classes are recomputed and
checked against goodalgo's json before the new ones are reported.
    run252.py -> numbers_new.json (+ old recompute in numbers_old_recomputed.json)"""
import json, sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyse as A  # noqa: E402  (classes252 copy, switchable classes)
from analyse_toolbox import TOOLBOX6  # noqa: E402

TYPES = {
    'old': [('single_echo', ['site2-prisma', 'site2-cimax', 'site2-skyra']),
            ('aniso', ['site4-skyra']),
            ('highres', ['site5-prisma']),
            ('borderline', ['site5-mr750']),
            ('similar', ['site1-achieva', 'site1-elition', 'site3-mr750w', 'site3-prisma', 'site6-ingenia'])],
    'new': [('single_echo', ['site2-prisma', 'site2-cimax', 'site2-skyra']),
            ('slices_2mm', ['site4-skyra', 'site5-prisma', 'site5-mr750']),
            ('similar', ['site1-achieva', 'site1-elition', 'site3-mr750w', 'site3-prisma', 'site6-ingenia'])],
}


def pipe_med(x):
    return x.groupby('pipeline').dev.median()


def types(d, good, which):
    """protocol_types.py compute(), with the type list for the given classes"""
    tr, isc, ip = (d[d['class'] == c] for c in ('test_retest', 'inter_scanner', 'inter_protocol'))
    diff = A.DIFFERENT_OLD if which == 'old' else A.DIFFERENT_NEW
    out = {}
    for key, sc in TYPES[which]:
        if key == 'borderline':
            isel = (isc.scanner_a.isin(sc) | isc.scanner_b.isin(sc)) & ~isc.scanner_a.isin(diff) & ~isc.scanner_b.isin(diff)
        elif key == 'similar':
            isel = isc.scanner_a.isin(sc) & isc.scanner_b.isin(sc)
        else:
            isel = isc.scanner_a.isin(sc) | isc.scanner_b.isin(sc)
        r = {}
        for pname, sel in (('all', None), ('good', good)):
            f = (lambda x: x) if sel is None else (lambda x: x[x.pipeline.isin(sel)])
            ipt, trt, it = f(ip[ip.scanner_a.isin(sc)]), f(tr[tr.scanner_a.isin(sc)]), f(isc[isel])
            lv = pipe_med(ipt)
            m = A.matched(it)
            mr = it.pivot_table(index=['pipeline', 'subject_a', 'scanner_a', 'scanner_b', 'run_a', 'run_b'],
                                columns='protocol', values='dev').dropna().reset_index()
            r[pname] = dict(local_vs_bridge=A.med(ipt), local_vs_bridge_p25=round(100 * lv.quantile(.25), 1),
                            local_vs_bridge_p75=round(100 * lv.quantile(.75), 1),
                            rescan_floor=A.med(trt), rescan_floor_bridge=A.med(trt[trt.protocol == 'bridge']),
                            rescan_floor_local=A.med(trt[trt.protocol == 'local']),
                            median_a=round(ipt.groupby('pipeline').slope.median().median(), 3),
                            inter_scanner=m,
                            inter_scanner_pairs=sorted(set(mr.scanner_a + '|' + mr.scanner_b)),
                            inter_scanner_subjects=sorted(mr.subject_a.unique()))
        out[key] = dict(scanners=sc, **r)
    return out


def matched_detail(isc, scanners):
    """scanner pairs and subjects behind the matched differing-locals comparison"""
    x = isc[isc.scanner_a.isin(scanners) | isc.scanner_b.isin(scanners)]
    m = x.pivot_table(index=['pipeline', 'subject_a', 'scanner_a', 'scanner_b', 'run_a', 'run_b'],
                      columns='protocol', values='dev').dropna().reset_index()
    g = m.groupby(['subject_a', 'scanner_a', 'scanner_b']).size().reset_index()
    return {s: sorted(set(h.scanner_a + '|' + h.scanner_b)) for s, h in g.groupby('subject_a')}


def run(d, good, which):
    A.set_classes(which)
    res = {'classes': dict(different=A.DIFFERENT, borderline=A.BORDERLINE)}
    res['differing'] = A.analyse(d, good)['differing']
    tb = list(TOOLBOX6.values())
    res['toolbox6_differing'] = A.analyse(d[d.pipeline.isin(tb)], tb)['differing']['all']
    res['types'] = types(d, good, which)
    isc = d[d['class'] == 'inter_scanner']
    res['differing_pairs_by_subject'] = matched_detail(isc, A.DIFFERENT)
    return res


def main():
    d = A.load(A.V12)
    good = sorted((HERE / 'good.txt').read_text().split())
    assert len(good) == 55 and d.pipeline.nunique() == 543
    old, new = run(d, good, 'old'), run(d, good, 'new')
    # the old recompute must equal goodalgo's numbers
    N = json.loads((HERE / 'numbers_old.json').read_text())['v12_2']['differing']
    assert old['differing'] == N, 'old differing != goodalgo numbers.json'
    PT = json.loads((HERE / 'protocol_types_old.json').read_text())
    for k, v in old['types'].items():
        for p in ('all', 'good'):
            for kk in ('local_vs_bridge', 'rescan_floor', 'median_a', 'inter_scanner', 'inter_scanner_pairs'):
                assert v[p][kk] == PT[k][p][kk], (k, p, kk, v[p][kk], PT[k][p][kk])
    TB = json.loads((HERE / 'toolbox_numbers_old.json').read_text())['toolbox6']['differing']['all']
    assert old['toolbox6_differing'] == TB, 'old toolbox6 != goodalgo toolbox_numbers.json'
    print('old classes reproduce goodalgo numbers.json, protocol_types.json, toolbox_numbers.json')
    (HERE / 'numbers_old_recomputed.json').write_text(json.dumps(old, indent=1))
    (HERE / 'numbers_new.json').write_text(json.dumps(new, indent=1))
    # figs.py (exec'd by the figure script) reads numbers.json: give it the new #12 numbers in the same layout
    n = json.loads((HERE / 'numbers_old.json').read_text())
    n['v12_2']['differing'] = new['differing']
    n['classes'] = 'decision 252 (only v12_2.differing recomputed; other sections as goodalgo)'
    (HERE / 'numbers.json').write_text(json.dumps(n, indent=1))
    (HERE / 'protocol_types.json').write_text(json.dumps(new['types'], indent=1))
    print(json.dumps(new, indent=1))


if __name__ == '__main__':
    main()
