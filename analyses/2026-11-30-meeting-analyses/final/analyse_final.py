#!/usr/bin/env python3
"""EMTP meeting 30 Nov 2026. The FINAL pipeline set (one setting per method, the one QSMxT runs, plus
the original authors' own pipelines; see final_set.md) against all 1,356, good (54) and toolbox (6), on the
v12.2 pair fits. Uses ../analyse.py unchanged (same definitions as numbers.json), and checks that 'all' and
'good' reproduce numbers.json exactly.
    analyse_final.py -> final_numbers.json, final_set.txt, per_pipeline_final.csv"""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / 'toolbox'))
import analyse as A  # noqa: E402
from analyse_toolbox import TOOLBOX6  # noqa: E402

# Variants dropped: not QSMxT's setting for the method (erosion dose checks, alternate rims, parity/parameter
# versions). Rule: QSM.rs *Params::default(), unless a Recommended (preselected) QSM.rs rule changes it.
DROP_STAGE = {
    # background removal
    'harperella-qsmrs.sti', 'harperella-qsmrs.erode3',
    'iharperella-qsmrs', 'iharperella-qsmrs.erode1', 'iharperella-qsmrs.erode3', 'iharperella-qsmrs.wholerim-erode3',
    'pdf-qsmrs', 'pdf-qsmrs.erode3', 'lbv-qsmrs.erode3',
    'vsharp-qsmrs.deconv', 'vsharp-qsmrs.qsmjl', 'ismv-qsmrs.qsmjl',
    # dipole inversion
    'star-qsmrs.sti', 'heidi-qsmrs.parity', 'ndi-qsmrs.maskp999', 'whqsm-qsmrs',
    # combined bfr+dipole
    'tfi-qsmrs.parity', 'tgv-qsmrs.parity', 'qsmart-qsmrs.parity',
}
AUTHOR_FM = ('laplacian-qsmrs.sti', 'laplacian-qsmrs.qsmart', 'fit-ppm-complex-qsmrs.parity')
# The authors' own pipelines (one each, authors' settings) = the toolbox-slide versions of these chains.
AUTHORS = {
    'MEDI toolbox (PDF + MEDI)': 'fit-ppm-complex-qsmrs.parity+pdf-qsmrs+medi-qsmrs',
    'MEDI toolbox (TFI)': 'fit-ppm-complex-qsmrs.parity+tfi-qsmrs.parity',
    'STI Suite iLSQR': 'laplacian-qsmrs.sti+vsharp-qsmrs+ilsqr-qsmrs',
    'STI Suite STAR-QSM': 'laplacian-qsmrs.sti+vsharp-qsmrs+star-qsmrs',
    'QSMART': 'laplacian-qsmrs.qsmart+qsmart-qsmrs.parity',
}


def final_set(all_p):
    keep = []
    for p in all_p:
        s = p.split('+')
        if s[0] in AUTHOR_FM:
            if p in AUTHORS.values():
                keep.append(p)
            continue
        if any(x in DROP_STAGE for x in s):
            continue
        keep.append(p)
    return sorted(keep)


def bfr_family(p):
    s = p.split('+')
    if len(s) == 1:
        return 'end-to-end'
    if len(s) == 2:
        return 'combined BFR + dipole'
    b = s[1].split('.')[0].replace('-qsmrs', '')
    return {'harperella': '(i)HARPERELLA', 'iharperella': '(i)HARPERELLA'}.get(b, b)


def main():
    v12 = A.load(A.V12)
    allp = sorted(v12.pipeline.unique())
    good = [g for g in A.top10(A.REPO / 'data/pipelines.csv') if g in set(allp)]
    fin = final_set(allp)
    sets = {'final': fin, 'all': allp, 'good': good, 'toolbox6': list(TOOLBOX6.values())}
    res = {}
    for k, p in sets.items():
        res[k] = dict(n=len(p), **A.analyse(v12[v12.pipeline.isin(p)], p))
        fam = {}
        for q in p:
            fam[bfr_family(q)] = fam.get(bfr_family(q), 0) + 1
        res[k]['bfr_family'] = {f: dict(n=n, pct=round(100 * n / len(p), 1)) for f, n in sorted(fam.items(), key=lambda x: -x[1])}
        res[k]['site2_fail'] = A.site2_fail(v12, p)
    res['final_good_overlap'] = len(set(fin) & set(good))
    res['final_toolbox6_overlap'] = sorted(set(fin) & set(TOOLBOX6.values()))
    # reproduction check against numbers.json
    num = json.loads((HERE.parent / 'numbers.json').read_text())['v12_2']
    full = A.analyse(v12, good)
    assert full == num, 'all-pipelines analysis does not reproduce numbers.json'
    assert res['all']['headline'] == num['headline'] and res['all']['test_retest'] == num['test_retest']
    assert res['all']['differing']['all'] == num['differing']['all']
    assert res['good']['differing']['all'] == num['differing']['top10'], 'good subset != numbers.json top10'
    tb = json.loads((HERE.parent / 'toolbox/toolbox_numbers.json').read_text())
    for k in ('good', 'toolbox6'):
        for sec in ('headline', 'test_retest', 'differing'):
            assert res[k][sec] == tb[k][sec], (k, sec)
    res['check'] = 'all == numbers.json v12_2 (whole analysis); good differing == numbers.json v12_2 top10; good and toolbox6 == toolbox_numbers.json'
    (HERE / 'final_numbers.json').write_text(json.dumps(res, indent=1))
    (HERE / 'final_set.txt').write_text('\n'.join(fin) + '\n')
    tab = A.pd.read_csv(HERE.parent / 'per_pipeline.csv')
    tab = tab[(tab.version == 'v12_2') & tab.pipeline.isin(fin)].copy()
    tab['bfr_family'] = tab.pipeline.map(bfr_family)
    tab.to_csv(HERE / 'per_pipeline_final.csv', index=False)
    print(json.dumps({k: dict(n=res[k]['n'], **res[k]['headline']) for k in sets}, indent=1))
    print('checks passed:', res['check'])


if __name__ == '__main__':
    main()
