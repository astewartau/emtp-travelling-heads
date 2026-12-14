#!/usr/bin/env python3
"""EMTP meeting 30 Nov 2026. Toolbox pipelines (QSMxT v12.2 --pipeline, total-chi ones) as an alternative
to the good pipelines, from the v12.2 matrix members that match them (no new runs). Uses ../analyse.py unchanged.
    analyse_toolbox.py -> toolbox_numbers.json + per_pipeline_toolbox.csv"""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import analyse as A  # noqa: E402

TOOLBOX6 = {
    'MEDI toolbox': 'fit-ppm-complex-qsmrs.parity+pdf-qsmrs+medi-qsmrs',
    'STI Suite iLSQR': 'laplacian-qsmrs.sti+vsharp-qsmrs+ilsqr-qsmrs',
    'STI Suite STAR-QSM': 'laplacian-qsmrs.sti+vsharp-qsmrs+star-qsmrs',
    'QSMART': 'laplacian-qsmrs.qsmart+qsmart-qsmrs.parity',
    'HEIDI': 'romeo-qsmrs+vsharp-qsmrs+heidi-qsmrs.parity',
    'UK Biobank': 'ukb-qsm',
}
EXTRA4 = {
    'MEDI toolbox, PDF 300 it.': 'fit-ppm-complex-qsmrs.parity+pdf-qsmrs.parity+medi-qsmrs',
    'STI STAR-QSM, script': 'laplacian-qsmrs.sti+vsharp-qsmrs+star-qsmrs.sti',
    'HEIDI, double': 'romeo-qsmrs+vsharp-qsmrs+heidi-qsmrs',
    'QSMART, base': 'laplacian-qsmrs.qsmart+qsmart-qsmrs',
}
TOOLBOX10 = {**TOOLBOX6, **EXTRA4}


def main():
    v12 = A.load(A.V12)
    good = [g for g in A.top10(A.REPO / 'data/pipelines.csv') if g in set(v12.pipeline)]
    assert good == sorted((HERE.parent / 'good.txt').read_text().split())
    sets = {'toolbox6': list(TOOLBOX6.values()), 'good': good,
            'all': sorted(v12.pipeline.unique())}
    for s in sets['toolbox6']:
        assert s in set(v12.pipeline), s
    res = {k: dict(n=len(p), **A.analyse(v12[v12.pipeline.isin(p)], p)) for k, p in sets.items()}
    res['site2_fail'] = {k: A.site2_fail(v12, p) for k, p in sets.items() if k != 'all'}
    # per-pipeline table
    isc = v12[v12['class'] == 'inter_scanner']
    per = isc.groupby(['pipeline', 'protocol']).dev.median().unstack()
    per['all'] = isc.groupby('pipeline').dev.median()
    tr = v12[v12['class'] == 'test_retest']
    per['test_retest'] = tr.groupby('pipeline').dev.median()
    per['test_retest_without_run1'] = tr[(tr.run_a != 'run1') & (tr.run_b != 'run1')].groupby('pipeline').dev.median()
    per['vs_bridge'] = v12[v12['class'] == 'inter_protocol'].groupby('pipeline').dev.median()
    per['n_rejected_pairs'] = v12.groupby('pipeline').slope.apply(lambda s: int(s.isna().sum()))
    per['n_pairs'] = v12.groupby('pipeline').slope.size()
    per['good'] = per.index.isin(good)
    names = {v: k for k, v in TOOLBOX10.items()}
    per['toolbox'] = per.index.map(names.get)
    per['toolbox6'] = per.index.isin(TOOLBOX6.values())
    per.reset_index().to_csv(HERE / 'per_pipeline_toolbox.csv', index=False)
    res['toolbox_members'] = TOOLBOX10
    (HERE / 'toolbox_numbers.json').write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k]['headline'] for k in sets}, indent=1))


if __name__ == '__main__':
    main()
