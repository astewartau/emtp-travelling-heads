#!/usr/bin/env python3
"""CLASSES252 COPY of goodalgo/analyse.py: differing-local classes switchable old (30 Nov) / new (decision 252).
EMTP meeting 30 Nov 2026. ALL542 COPY: every analysis restricted to the pipelines in set.txt (543 =
final_set.txt + the HEIDI toolbox chain); good = top 10 % of the set's scored pipelines. No update-B section.
Original docstring follows. Issue analyses (#2, #8, #10, #14) recomputed from the QSM-CI pair-fit
payloads: update B (QSM-CI fde3619, v11 era, old ids mapped to site-numbered ids) and v12.2 final
($EMTP_WORK/2026-10-27-v12/final). Same definitions as analysis/followup.py in emtp-travelling-heads: per pipeline the
median over pairs, then the median over pipelines. Good pipelines = top 10 % by full-pipeline simulation XSIM
on the v11 simulation scores (~/code/emtp-travelling-heads/data/pipelines.csv; primary, decision 240(1)); the
top 10 % on the v12.2 simulation scores (repo-v12/data/pipelines.csv, QSM-CI 8524cef) is a sensitivity check
(key 'sens_v12_2_scores').
    analyse.py  -> numbers.json + printed tables"""
import json, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).parent
QSMCI = Path.home() / 'code/QSM-CI'
REPO = Path.home() / 'code/emtp-travelling-heads'
V12 = Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/final'
sys.path.insert(0, str(Path(os.environ['EMTP_WORK']) / '2026-10-27-v12'))
from rename_ids import TOK  # noqa: E402
# decision 251: scores of each pipeline's algorithm combination (variant tags stripped; toolbox chains take the
# original toolboxes' own chain), from $EMTP_WORK/2026-11-30-deck/goodset-algo/goodset.py (QSM-CI e7e2043 v11 / 8524cef v12.2)
V11_ALGO = HERE / 'scores_v11_algo.csv'
V122_ALGO = HERE / 'scores_v12_2_algo.csv'
SET = set(l.strip() for l in (HERE / 'set.txt').read_text().split() if l.strip())

VENDOR = {'site1-achieva': 'Philips', 'site1-elition': 'Philips', 'site4-skyra': 'Siemens', 'site5-mr750': 'GE',
          'site5-prisma': 'Siemens', 'site6-ingenia': 'Philips', 'site2-prisma': 'Siemens', 'site2-cimax': 'Siemens',
          'site2-skyra': 'Siemens', 'site3-mr750w': 'GE', 'site3-prisma': 'Siemens'}
# decision 252 (1 Dec 2026): site5-mr750 moves from borderline to different (both site5 locals were acquired with
# 2 mm slices and interpolated to 1 mm by the scanner). OLD = the 30 Nov classes, kept to reproduce goodalgo/.
DIFFERENT_OLD = ['site2-prisma', 'site2-cimax', 'site2-skyra', 'site4-skyra', 'site5-prisma']
BORDERLINE_OLD = ['site5-mr750']
DIFFERENT_NEW = ['site2-prisma', 'site2-cimax', 'site2-skyra', 'site4-skyra', 'site5-prisma', 'site5-mr750']
BORDERLINE_NEW = []
DIFFERENT, BORDERLINE = DIFFERENT_NEW, BORDERLINE_NEW


def set_classes(which):
    global DIFFERENT, BORDERLINE
    DIFFERENT, BORDERLINE = (DIFFERENT_OLD, BORDERLINE_OLD) if which == 'old' else (DIFFERENT_NEW, BORDERLINE_NEW)


def ren(s):
    for o, n in TOK.items():
        s = s.replace(o, n)
    return s


def load(dirpath, rename=False):
    idx = json.loads((dirpath / 'repro.json').read_text())
    if rename:
        idx = json.loads(ren(json.dumps(idx)))
    desc = idx['fits']
    shape = desc['shape']
    n = shape[0] * shape[1]
    cols = {}
    for f in desc['files']:
        raw = np.frombuffer((dirpath / f['file']).read_bytes(), dtype=desc['dtype'])
        for i, name in enumerate(f['fields']):
            cols[name] = raw[i * n:(i + 1) * n].reshape(shape)
    acq = idx['acquisitions']
    pairs = pd.DataFrame(idx['pairs'])
    for side in 'ab':
        for k in ('subject', 'scanner', 'protocol', 'run'):
            pairs[f'{k}_{side}'] = pairs[side].map(lambda a: acq[a][k])
    pairs['pair'] = np.arange(len(pairs))
    slope = cols['slope'].astype(float)
    nroi = cols['n_rois']
    bad = ~np.isfinite(slope) | (np.abs(slope - 1) > 2.0) | (nroi < 8)
    # rejected entries from the index too
    pid = {p: i for i, p in enumerate(idx['pipelines'])}
    for p, rej in idx.get('rejected', {}).items():
        for r in rej:
            bad[pid[p], r['pair']] = True
    slope[bad] = np.nan
    long = pd.DataFrame(slope, index=idx['pipelines']).stack().rename('slope').reset_index()
    long.columns = ['pipeline', 'pair', 'slope']
    d = long.merge(pairs, on='pair')
    d['dev'] = (d.slope - 1).abs()
    d['protocol'] = np.where(d.protocol_a == d.protocol_b, d.protocol_a, 'local_vs_bridge')
    d = d[d.pipeline.isin(SET)].reset_index(drop=True)
    assert d.pipeline.nunique() == len(SET)
    return d


def med(d, col='dev'):
    """median over pipelines of the per-pipeline median over pairs (in %)"""
    if d.empty:
        return float('nan')
    return round(100 * d.groupby('pipeline')[col].median().median(), 1)


def vendor_group(r):
    va, vb = VENDOR[r.scanner_a], VENDOR[r.scanner_b]
    same_site = r.scanner_a.split('-')[0] == r.scanner_b.split('-')[0]
    k = ' vs '.join(sorted([va, vb]))
    return k + (', same site' if same_site else '')


def matched(isc):
    key = ['pipeline', 'subject_a', 'scanner_a', 'scanner_b', 'run_a', 'run_b']
    m = isc.pivot_table(index=key, columns='protocol', values='dev').dropna()
    if m.empty:
        return None
    per = m.groupby('pipeline').median()
    return dict(bridge=round(100 * per.bridge.median(), 1), local=round(100 * per.local.median(), 1),
                bridge_lower=round(100 * (per.bridge < per.local).mean()),
                scanner_pairs=int(m.reset_index()[['scanner_a', 'scanner_b']].drop_duplicates().shape[0]),
                subjects=int(m.reset_index().subject_a.nunique()))


def analyse(d, good):
    out = {}
    tr, isc, ip = (d[d['class'] == c] for c in ('test_retest', 'inter_scanner', 'inter_protocol'))
    out['headline'] = dict(inter_scanner=med(isc), inter_scanner_bridge=med(isc[isc.protocol == 'bridge']),
                           inter_scanner_local=med(isc[isc.protocol == 'local']), test_retest=med(tr),
                           vs_bridge=med(ip), n_pipelines=int(d.pipeline.nunique()))
    # #2 / #10 test-retest
    t = tr.copy()
    t['lna'] = np.log(t.slope)
    no1 = t[(t.run_a != 'run1') & (t.run_b != 'run1')]
    def sym_sd(x):
        v = x.dropna().values
        return np.std(np.concatenate([v, -v])) if len(v) else np.nan
    o = {}
    for prot in ('bridge', 'local'):
        tp = t[t.protocol == prot]
        o[prot] = dict(median_dev=med(tp), median_dev_without_run1=med(no1[no1.protocol == prot]),
                       sd_lna_symmetrised=round(100 * tp.groupby('pipeline').lna.apply(sym_sd).median(), 1),
                       mean_a_minus_1=round(100 * (tp.groupby('pipeline').slope.median() - 1).median(), 1))
    out['test_retest'] = o
    # #8 vendor
    isc = isc.copy()
    isc['vendor'] = isc.apply(vendor_group, axis=1)
    v = {}
    for g, h in isc.groupby('vendor'):
        hg = h[h.pipeline.isin(good)]
        v[g] = dict(scanner_pairs=int(h[['scanner_a', 'scanner_b']].drop_duplicates().shape[0]),
                    subjects=int(h.subject_a.nunique()),
                    bridge=med(h[h.protocol == 'bridge']), local=med(h[h.protocol == 'local']),
                    bridge_top10=med(hg[hg.protocol == 'bridge']), local_top10=med(hg[hg.protocol == 'local']))
    tg = tr[tr.pipeline.isin(good)]
    v['test_retest_by_vendor'] = {vend: dict(bridge=med(tr[(tr.scanner_a.map(VENDOR) == vend) & (tr.protocol == 'bridge')]),
                                             local=med(tr[(tr.scanner_a.map(VENDOR) == vend) & (tr.protocol == 'local')]),
                                             all=med(tr[tr.scanner_a.map(VENDOR) == vend]),
                                             all_top10=med(tg[tg.scanner_a.map(VENDOR) == vend]),
                                             scanners=int(tr[tr.scanner_a.map(VENDOR) == vend].scanner_a.nunique()))
                                  for vend in ('Philips', 'Siemens', 'GE')}
    out['vendor'] = v
    # #14 different locals
    diff = isc[isc.scanner_a.isin(DIFFERENT) | isc.scanner_b.isin(DIFFERENT)]
    sim = isc[~isc.scanner_a.isin(DIFFERENT + BORDERLINE) & ~isc.scanner_b.isin(DIFFERENT + BORDERLINE)]
    r = {}
    for pname, sel in (('all', None), ('top10', good)):
        f = (lambda x: x) if sel is None else (lambda x: x[x.pipeline.isin(sel)])
        rr = {'different': matched(f(diff)), 'similar': matched(f(sim)), 'all_pairs': matched(f(isc)),
              'all_pairs_without_s002001': matched(f(isc[isc.subject_a != 's002001']))}
        for s in sorted(diff.subject_a.unique()):
            rr[f'different_without_{s}'] = matched(f(diff[diff.subject_a != s]))
        ipd = f(ip[ip.scanner_a.isin(DIFFERENT)])
        trd = f(tr[tr.scanner_a.isin(DIFFERENT)])
        rr['local_vs_bridge_different'] = dict(dev=med(ipd), floor=med(trd),
                                               median_a=round(ipd.groupby('pipeline').slope.median().median(), 3))
        rr['local_vs_bridge_site2'] = dict(dev=med(f(ip[ip.scanner_a.str.startswith('site2')])),
                                           floor=med(f(tr[tr.scanner_a.str.startswith('site2')])))
        rr['test_retest_site2'] = dict(bridge=med(f(tr[tr.scanner_a.str.startswith('site2') & (tr.protocol == 'bridge')])),
                                       local=med(f(tr[tr.scanner_a.str.startswith('site2') & (tr.protocol == 'local')])))
        r[pname] = rr
    out['differing'] = r
    return out


def family(p):
    s = p.split('+')
    fm = s[0] if len(s) > 1 else 'end-to-end'
    if fm.startswith('laplacian-qsmrs.sti'):
        return 'Laplacian (STI)'
    if fm.startswith('laplacian'):
        return 'Laplacian'
    if fm.startswith('romeo'):
        return 'ROMEO'
    return 'Other'


def top10(csv):
    pipes = pd.read_csv(csv).set_index('pipeline').challenge2_xsim_full_pipeline.dropna()
    pipes = pipes[pipes.index.isin(SET)]
    return sorted(pipes.index[pipes >= pipes.quantile(0.9)])


def site2_fail(d, good):
    """good pipelines whose local-vs-bridge slope a (median over pairs) exceeds 1.2 on any site 2 scanner
    (local chi > 1.2x bridge); also the count with |a - 1| > 0.2 either way"""
    ip = d[(d['class'] == 'inter_protocol') & d.scanner_a.str.startswith('site2') & d.pipeline.isin(good)]
    per = ip.groupby(['pipeline', 'scanner_a']).slope.median().unstack()
    mx = per.max(axis=1)
    bad = mx[mx > 1.2]
    return dict(n=int(len(bad)), max_a_min=round(float(bad.min()), 2) if len(bad) else None,
                max_a_max=round(float(bad.max()), 2) if len(bad) else None,
                n_abs_dev_over_20=int(((per - 1).abs() > 0.2).any(axis=1).sum()))


def main():
    good = top10(V11_ALGO)
    good_v122 = top10(V122_ALGO)
    v12 = load(V12)
    assert good == sorted((HERE / 'good.txt').read_text().split())
    res = {'n_pipelines': int(v12.pipeline.nunique()), 'good_pipelines_n': len(good), 'good_set_scores': 'v11',
           'v12_2': analyse(v12, good), 'v12_2_site2_fail': site2_fail(v12, good),
           'sens_v12_2_scores': {'good_pipelines_n': len(good_v122), 'overlap_with_v11_set': len(set(good) & set(good_v122)),
                                 'v12_2': analyse(v12, good_v122), 'v12_2_site2_fail': site2_fail(v12, good_v122)}}
    d = v12
    isc = d[d['class'] == 'inter_scanner']
    per = isc.groupby(['pipeline', 'protocol']).dev.median().unstack()
    per['all'] = isc.groupby('pipeline').dev.median()
    per['test_retest'] = d[d['class'] == 'test_retest'].groupby('pipeline').dev.median()
    per['vs_bridge'] = d[d['class'] == 'inter_protocol'].groupby('pipeline').dev.median()
    per['version'] = 'v12_2'
    tab = per.reset_index()
    tab['family'] = tab.pipeline.map(family)
    tab['good'] = tab.pipeline.isin(good)
    tab['good_v12_2_scores'] = tab.pipeline.isin(good_v122)
    tab.to_csv(HERE / 'per_pipeline.csv', index=False)
    (HERE / 'numbers.json').write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
