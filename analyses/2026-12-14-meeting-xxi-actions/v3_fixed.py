"""V3 check redone with the 6 Dec mask fix: s002001 site2 (prisma/cimax/skyra), simse17 vs bridge vs real single-echo local.
Same definitions as $EMTP_WORK/2026-12-01-simprot-pilot/analyse.py (orthogonal slope over regions, >=8 regions, |a-1|<=2).
Inputs: published v12 regional_chi (bridge, local), campaign-fix sim_rois_fix.csv (simse17, fixed),
campaign-fix fix_rois.json (fixed ROMEO-chain values on the real locals, 47 chains). Aggregates only."""
import csv, gzip, json, itertools, collections, numpy as np
P = '$EMTP_WORK/2026-12-01-simprot-pilot/'
def fit(x, y):
    xm, ym = x.mean(), y.mean()
    _, _, vt = np.linalg.svd(np.stack([x - xm, y - ym]).T, full_matrices=False)
    return vt[0, 1] / vt[0, 0]
S61 = [l.strip() for l in open('$EMTP_WORK/2026-10-27-v12/meeting-figs/simset_61.txt') if l.strip()]
SC = [f's002001-site2-{x}' for x in ('prisma', 'cimax', 'skyra')]
keep = lambda a: any(a.startswith(s) for s in SC)
vals = collections.defaultdict(dict)
with gzip.open('$EMTP_WORK/2026-10-27-v12/meeting-figs/repo-v12/data/regional_chi.csv.gz', 'rt') as f:
    for r in csv.DictReader(f):
        if keep(r['acquisition']) and r['pipeline'] in S61:
            vals[(r['pipeline'], r['acquisition'])][r['label']] = float(r['mean_ppm'])
pub_local = {k: dict(v) for k, v in vals.items() if '-local-' in k[1]}
nfix = 0
for k, v in json.load(open(P + 'campaign-fix/fix_rois.json')).items():
    p, a, l = k.split('|')
    if keep(a) and '-local-run' in a and p in S61 and (p, a) in vals:
        vals[(p, a)][l] = v; nfix += 1
with open(P + 'campaign-fix/sim_rois_fix.csv') as f:
    for r in csv.DictReader(f):
        if keep(r['acquisition']) and '-simse17-' in r['acquisition'] and r['pipeline'] in S61:
            vals[(r['pipeline'], r['acquisition'])][r['label']] = float(r['mean_ppm'])
def pair(p, ax, ay, src=vals):
    vx, vy = src.get((p, ax)), src.get((p, ay))
    if not vx or not vy: return None
    c = sorted(set(vx) & set(vy))
    if len(c) < 8: return None
    a = fit(np.array([vx[k] for k in c]), np.array([vy[k] for k in c]))
    return a if abs(a - 1) <= 2 else None
def med(p, pairs, src=vals):
    ok = [v for v in (pair(p, x, y, src) for x, y in pairs) if v is not None]
    return (100 * np.median(np.abs(np.array(ok) - 1)), np.median(ok)) if ok else (np.nan, np.nan)
A = lambda s, pr, k: f'{s}-{pr}-run{k}'
R = (1, 2, 3)
cols = {
 'simse17 k vs bridge j!=k': lambda p: med(p, [(A(s,'bridge',j), A(s,'simse17',k)) for s in SC for k in R for j in R if j != k]),
 'real local k vs bridge k (fixed)': lambda p: med(p, [(A(s,'bridge',k), A(s,'local',k)) for s in SC for k in R]),
 'real local k vs bridge k (published)': lambda p: med(p, [(A(s,'bridge',k), A(s,'local',k)) for s in SC for k in R], {**vals, **pub_local}),
 'simse17 k vs real local k (fixed)': lambda p: med(p, [(A(s,'local',k), A(s,'simse17',k)) for s in SC for k in R]),
 'bridge test-retest': lambda p: med(p, [(A(s,'bridge',i), A(s,'bridge',j)) for s in SC for i, j in itertools.combinations(R, 2)]),
}
res = {p: {c: f(p) for c, f in cols.items()} for p in S61}
print(f'fixed local ROI values applied: {nfix}; pipelines: {len(S61)}')
show = ['romeo-qsmrs+vsharp-qsmrs+ilsqr-qsmrs', 'laplacian-qsmrs+vsharp-qsmrs+ilsqr-qsmrs', 'romeo-qsmrs+vsharp-qsmrs+heidi-qsmrs.parity',
        'fit-ppm-complex-qsmrs.parity+pdf-qsmrs+medi-qsmrs', 'laplacian-qsmrs.sti+vsharp-qsmrs+star-qsmrs', 'laplacian-qsmrs.qsmart+qsmart-qsmrs.parity', 'ukb-qsm']
print('| pipeline | ' + ' | '.join(cols) + ' |'); print('|---' * (len(cols) + 1) + '|')
for p in show:
    if p in res: print(f'| {p} | ' + ' | '.join(f'{v[0]:.1f} ({v[1]:.3f})' for v in res[p].values()) + ' |')
for name, sel in [('median, all 61', S61), ('median, ROMEO chains (fixed)', [p for p in S61 if p.startswith('romeo')]),
                  ('median, non-ROMEO', [p for p in S61 if not p.startswith('romeo')])]:
    print(f'| {name} (n={len(sel)}) | ' + ' | '.join(f'{np.nanmedian([res[p][c][0] for p in sel]):.1f}' for c in cols) + ' |')
