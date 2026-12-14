#!/usr/bin/env python3
"""EMTP meeting 30 Nov 2026, #14 broken down by type of differing local protocol (v12.2 final pair fits,
same definitions as analyse.py: per pipeline the median over pairs, then the median over pipelines).
Good pipelines = the D9 set in per_pipeline.csv (column good, 54 pipelines).
    protocol_types.py -> protocol_types.json (next to this script) + protocol_types.png (FIGS_OUT)"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import analyse as A

HERE = Path(__file__).parent
TYPES = [  # (key, label, scanners)
    ('single_echo', 'Single echo, 0.8 mm\nsite 2 ×3 (s002001)', ['site2-prisma', 'site2-cimax', 'site2-skyra']),
    ('aniso', '2 mm slices\nsite4-skyra (s004001)', ['site4-skyra']),
    ('highres', '0.75 mm in-plane, 8 echoes\nsite5-prisma (s005001, s005002)', ['site5-prisma']),
    ('borderline', 'Borderline: 8 echoes, 0.94 mm\nsite5-mr750 (s005001, s005002)', ['site5-mr750']),
    ('similar', 'Similar locals\nsites 1, 3, 6', ['site1-achieva', 'site1-elition', 'site3-mr750w', 'site3-prisma', 'site6-ingenia']),
]
DIFF = A.DIFFERENT


def pipe_med(x):
    return x.groupby('pipeline').dev.median()


def compute(d, good):
    tr, isc, ip = (d[d['class'] == c] for c in ('test_retest', 'inter_scanner', 'inter_protocol'))
    out = {}
    for key, label, sc in TYPES:
        if key == 'borderline':
            isel = (isc.scanner_a.isin(sc) | isc.scanner_b.isin(sc)) & ~isc.scanner_a.isin(DIFF) & ~isc.scanner_b.isin(DIFF)
        elif key == 'similar':
            isel = isc.scanner_a.isin(sc) & isc.scanner_b.isin(sc)
        else:
            isel = isc.scanner_a.isin(sc) | isc.scanner_b.isin(sc)
        r = {}
        for pname, sel in (('all', None), ('good', good)):
            f = (lambda x: x) if sel is None else (lambda x: x[x.pipeline.isin(sel)])
            ipt, trt, it = f(ip[ip.scanner_a.isin(sc)]), f(tr[tr.scanner_a.isin(sc)]), f(isc[isel])
            lv, fl = pipe_med(ipt), pipe_med(trt)
            m = A.matched(it)
            r[pname] = dict(local_vs_bridge=A.med(ipt), local_vs_bridge_p25=round(100 * lv.quantile(.25), 1),
                            local_vs_bridge_p75=round(100 * lv.quantile(.75), 1),
                            rescan_floor=A.med(trt), rescan_floor_bridge=A.med(trt[trt.protocol == 'bridge']),
                            rescan_floor_local=A.med(trt[trt.protocol == 'local']),
                            median_a=round(ipt.groupby('pipeline').slope.median().median(), 3),
                            inter_scanner=m,
                            inter_scanner_pairs=sorted(set(it.scanner_a + '|' + it.scanner_b)))
        out[key] = dict(label=label, scanners=sc, **r)
    return out


def main():
    d = A.load(A.V12)
    pp = pd.read_csv(HERE / 'per_pipeline.csv')
    good = sorted(pp[(pp.version == 'v12_2') & pp.good].pipeline)
    assert good == sorted((HERE / 'good.txt').read_text().split()), len(good)
    res = compute(d, good)
    # check against numbers.json (#14 pooled)
    N = json.loads((HERE / 'numbers.json').read_text())['v12_2']['differing']
    allsc = sum((t[2] for t in TYPES[:3]), [])
    ip = d[(d['class'] == 'inter_protocol') & d.scanner_a.isin(allsc)]
    assert A.med(ip) == N['all']['local_vs_bridge_different']['dev'], (A.med(ip), N['all']['local_vs_bridge_different'])
    (HERE / 'protocol_types.json').write_text(json.dumps(res, indent=1))
    for k, v in res.items():
        for p in ('all', 'good'):
            x = v[p]; m = x['inter_scanner']
            print(f"{k:12s} {p:4s} lvb {x['local_vs_bridge']:5.1f} [{x['local_vs_bridge_p25']}-{x['local_vs_bridge_p75']}] a={x['median_a']} floor {x['rescan_floor']} (b {x['rescan_floor_bridge']} l {x['rescan_floor_local']}) | isc b {m['bridge']} l {m['local']} lower {m['bridge_lower']}% pairs {m['scanner_pairs']} subj {m['subjects']}")


if __name__ == '__main__':
    main()
