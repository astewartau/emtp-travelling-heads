# Independent #2 / #5 recompute from regional chi (original repo-v12 data, filtered to the 543 set).
import numpy as np, pandas as pd
from pathlib import Path
R = Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/repo-v12/data'
setl = set(l.strip() for l in open(Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/final/final_set.txt') if l.strip()) | {'romeo-qsmrs+vsharp-qsmrs+heidi-qsmrs.parity'}
reg = pd.read_csv(R/'regional_chi.csv.gz', usecols=['pipeline','acquisition','label','mean_ppm'])
reg = reg[reg.pipeline.isin(setl)]
print('pipelines in regional', reg.pipeline.nunique())
acq = pd.read_csv(R/'acquisitions.csv').set_index('acquisition')
def ofit(x, y):
    xm, ym = x.mean(), y.mean()
    _, _, vt = np.linalg.svd(np.stack([x-xm, y-ym]).T, full_matrices=False)
    a = vt[0,1]/vt[0,0]; return a, ym - a*xm
def fitd(vx, vy):
    c = sorted(set(vx) & set(vy))
    if len(c) < 8: return None
    x = np.array([vx[k] for k in c]); y = np.array([vy[k] for k in c])
    if x.std() < 1e-6 or y.std() < 1e-6: return None
    a, b = ofit(x, y)
    return None if abs(a-1) > 2 else (a, b)
# pairs
by = {(r.subject, r.scanner, r.protocol, r.run): i for i, r in acq.iterrows()}
trp, ipp = [], []
for (s, sc, p, ru), i in by.items():
    for ru2 in ('run2','run3'):
        if ru2 > ru and (s,sc,p,ru2) in by: trp.append((i, by[(s,sc,p,ru2)], s, sc, p))
    if p == 'bridge' and (s,sc,'local',ru) in by: ipp.append((i, by[(s,sc,'local',ru)], s, sc, ru))
rows_tr, rows_ip = [], []; vals_all = {}
for pipe, g in reg.groupby('pipeline'):
    vals = {a: dict(zip(h.label, h.mean_ppm)) for a, h in g.groupby('acquisition')}
    vals_all[pipe] = vals
    for ax, ay, s, sc, p in trp:
        if ax in vals and ay in vals:
            f = fitd(vals[ax], vals[ay])
            if f: rows_tr.append((pipe, p, f[0]))
    for ax, ay, s, sc, ru in ipp:
        if ax in vals and ay in vals:
            f = fitd(vals[ax], vals[ay])
            if f: rows_ip.append((pipe, sc, s, ru, ax, ay, f[0], f[1]))
tr = pd.DataFrame(rows_tr, columns=['pipeline','prot','a'])
for prot, h in tr.groupby('prot'):
    g = h.groupby('pipeline').a
    sd = g.std(); sym = h.assign(l2=np.log(h.a)**2).groupby('pipeline').l2.agg(lambda v: np.sqrt(2*v.sum()/(2*len(v)-1)))
    print(f'#2 {prot}: median|a-1| {100*g.apply(lambda v:(v-1).abs().median()).median():.2f} SD fitted {100*sd.median():.3f} SD sym {100*sym.median():.3f} mean a-1 {100*(g.mean()-1).median():.2f}')
ip = pd.DataFrame(rows_ip, columns=['pipeline','scanner','subject','run','ax','ay','a','b'])
ns = ip.groupby('scanner').subject.nunique(); scs = ns[ns>=2].index; print('scanners>=2 subj', dict(ns[ns>=2]))
ps = ip.groupby(['pipeline','scanner','subject'])[['a','b']].median()
rows = []
for r in ip[ip.scanner.isin(scs)].itertuples():
    own = ps.loc[(r.pipeline, r.scanner)]; oth = own.drop(index=r.subject)
    if oth.empty: continue
    a, b = oth.a.median(), oth.b.median()
    vy = {k: (v-b)/a for k, v in vals_all[r.pipeline][r.ay].items()}
    f = fitd(vals_all[r.pipeline][r.ax], vy)
    rows.append((r.pipeline, r.scanner, abs(r.a-1), abs(f[0]-1) if f else np.nan))
c = pd.DataFrame(rows, columns=['pipeline','scanner','none','loso'])
def summ(d):
    g = d.groupby('pipeline')[['none','loso']].median()
    return round(100*g.none.median(),2), round(100*g.loso.median(),2), round(100*(g.loso<g.none).mean(),1)
print('#5 all', summ(c))
for s in scs: print('#5', s, summ(c[c.scanner==s]))
sda = ps.a.groupby(['pipeline','scanner']).std()
for s in scs: print('#5 SD of a over subjects', s, round(100*sda.xs(s, level='scanner').dropna().median(),2))
