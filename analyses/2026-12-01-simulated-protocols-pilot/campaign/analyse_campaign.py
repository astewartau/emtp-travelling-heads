"""Campaign analysis: simulated protocols vs bridge. Aggregates only. usage: analyse_campaign.py sim_rois.csv"""
import sys, csv, gzip, itertools, collections, statistics as st
import numpy as np
MF = '$EMTP_WORK/2026-10-27-v12/meeting-figs'
DATA = MF + '/repo-v12/data'
MIN_PAIR_ROIS, CAP = 8, 2.0
def fit(x, y):
    xm, ym = x.mean(), y.mean(); _, _, vt = np.linalg.svd(np.stack([x-xm, y-ym]).T, full_matrices=False)
    return vt[0,1]/vt[0,0]
ALL = [l.strip() for l in open(MF+'/simset_61.txt') if l.strip()]
GOOD = [l.strip() for l in open(MF+'/goodalgo/good.txt') if l.strip()]
TB6 = ['fit-ppm-complex-qsmrs.parity+pdf-qsmrs+medi-qsmrs', 'laplacian-qsmrs.sti+vsharp-qsmrs+ilsqr-qsmrs',
       'laplacian-qsmrs.sti+vsharp-qsmrs+star-qsmrs', 'laplacian-qsmrs.qsmart+qsmart-qsmrs.parity',
       'romeo-qsmrs+vsharp-qsmrs+heidi-qsmrs.parity', 'ukb-qsm']
SETS = {'all 61': ALL, 'good 55': GOOD, 'toolbox 6': TB6}
PS = set(ALL)
vals = collections.defaultdict(dict)
with gzip.open(DATA+'/regional_chi.csv.gz', 'rt') as f:
    for r in csv.DictReader(f):
        if r['pipeline'] in PS and '-bridge-' in r['acquisition'] and r['acquisition'].startswith('s00'):
            vals[(r['pipeline'], r['acquisition'])][r['label']] = float(r['mean_ppm'])
for r in csv.DictReader(open(sys.argv[1])):
    if r['pipeline'] in PS: vals[(r['pipeline'], r['acquisition'])][r['label']] = float(r['mean_ppm'])
acq = list(csv.DictReader(open(DATA+'/acquisitions.csv')))
order = {}
for a in acq:
    if a['protocol'] == 'bridge': order[(a['subject'], a['scanner'])] = int(a['scanner_order'])
subj_sc = collections.defaultdict(list)
for (s, sc), o in sorted(order.items(), key=lambda kv: (kv[0][0], kv[1], kv[0][1])): subj_sc[s].append(sc)
R = (1, 2, 3)
A = lambda s, sc, p, k: f'{s}-{sc}-{p}-run{k}'
cache = {}
def dev(p, ax, ay):
    key = (p, ax, ay)
    if key not in cache:
        vx, vy = vals.get((p, ax)), vals.get((p, ay)); out = None
        if vx and vy:
            c = sorted(set(vx) & set(vy))
            if len(c) >= MIN_PAIR_ROIS:
                x = np.array([vx[k] for k in c]); y = np.array([vy[k] for k in c])
                if x.std() > 1e-6 and y.std() > 1e-6:
                    a = fit(x, y)
                    if abs(a-1) <= CAP: out = abs(a-1)
        cache[key] = out
    return cache[key]
def med(p, pairs):
    v = [d for d in (dev(p, x, y) for x, y in pairs) if d is not None]
    return st.median(v) if v else None
def pairs_same(prot, subjects):  # (a) sim run k vs bridge run j != k ; floor bridge-bridge test-retest
    if prot == 'bridge':
        return [(A(s,sc,'bridge',i), A(s,sc,'bridge',j)) for s in subjects for sc in subj_sc[s] for i, j in itertools.combinations(R, 2)]
    return [(A(s,sc,'bridge',j), A(s,sc,prot,k)) for s in subjects for sc in subj_sc[s] for k in R for j in R if j != k]
def inter_keys(subjects):
    return [(s, sa, sb, i, j) for s in subjects for sa, sb in itertools.combinations(subj_sc[s], 2) for i in R for j in R]
def inter_matched(p, prot, subjects):
    """(bridge median, sim median) over the inter-scanner pairs where BOTH the bridge pair and the sim pair have a fit"""
    b, m = [], []
    for s, sa, sb, i, j in inter_keys(subjects):
        db = dev(p, A(s,sa,'bridge',i), A(s,sb,'bridge',j)); dm = dev(p, A(s,sa,prot,i), A(s,sb,prot,j))
        if db is not None and dm is not None: b.append(db); m.append(dm)
    return (st.median(b), st.median(m)) if b else (None, None)
SUBJ = sorted(subj_sc)
PROTS = ['sim2mm', 'simse17', 'simde', 'simukb']
ROMEO = lambda p: p.startswith('romeo-qsmrs')
rows = []
for prot in PROTS:
    for p in ALL:
        rows.append(dict(protocol=prot, pipeline=p,
            sim_vs_bridge=med(p, pairs_same(prot, SUBJ)), bridge_retest=med(p, pairs_same('bridge', SUBJ)),
            **dict(zip(('inter_bridge', 'inter_sim'), inter_matched(p, prot, SUBJ))),
            flag='romeo-simse17' if prot == 'simse17' and ROMEO(p) else ''))
with open('per_pipeline.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, list(rows[0])); w.writeheader()
    for r in rows: w.writerow({k: (round(100*v, 2) if isinstance(v, float) else v) for k, v in r.items()})
M = lambda xs: (f"{100*st.median(xs):.1f}" if xs else '–')
def table(set_name, pipes, excl_flag=False):
    out = []
    for prot in PROTS:
        rr = [r for r in rows if r['protocol'] == prot and r['pipeline'] in pipes and not (excl_flag and r['flag'])]
        g = lambda k: [r[k] for r in rr if r[k] is not None]
        both = [r for r in rr if r['inter_bridge'] is not None and r['inter_sim'] is not None]
        share = f"{100*sum(r['inter_bridge'] < r['inter_sim'] for r in both)/len(both):.0f} % ({len(both)})" if both else '–'
        loso = []
        for hold in SUBJ:
            keep = [s for s in SUBJ if s != hold]
            ok = [x for x in (inter_matched(r['pipeline'], prot, keep) for r in rr) if x[0] is not None]
            if ok: loso.append((st.median([b for b, _ in ok]), st.median([s for _, s in ok]), sum(b < s for b, s in ok)/len(ok)))
        lo = (f"{100*min(x[0] for x in loso):.1f}–{100*max(x[0] for x in loso):.1f} | {100*min(x[1] for x in loso):.1f}–{100*max(x[1] for x in loso):.1f} | "
              f"{100*min(x[2] for x in loso):.0f}–{100*max(x[2] for x in loso):.0f} %") if loso else '– | – | –'
        out.append(f"| {prot} | {len(rr)} | {M(g('sim_vs_bridge'))} | {M(g('bridge_retest'))} | {M(g('inter_bridge'))} | {M(g('inter_sim'))} | {share} | {lo} |")
    return out
print("Median over pipelines of the per-pipeline median |a−1| %. (a) sim run k vs bridge run j≠k, same scanner; floor = bridge test-retest. (b) inter-scanner, same subjects/scanner pairs/run pairs. (c) leave-one-subject-out ranges for (b).\n")
for name, pipes in SETS.items():
    for excl in ((False, True) if name != 'toolbox 6' else (False, True)):
        print(f"\n#### {name}" + (" — simse17 without the flagged ROMEO chains" if excl else "") + "\n")
        print("| Protocol | n pipelines | (a) sim vs bridge | bridge test-retest | (b) inter-scanner bridge | (b) inter-scanner sim | (b) bridge better in | (c) LOSO bridge | (c) LOSO sim | (c) LOSO bridge-better share |")
        print("|---|---|---|---|---|---|---|---|---|---|")
        t = table(name, pipes, excl)
        print("\n".join(t if not excl else [l for l in t if l.startswith('| simse17')]))
