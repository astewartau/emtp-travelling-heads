import sys, itertools, collections
import numpy as np, csv, gzip
sys.path.insert(0, '$EMTP_WORK/2026-10-27-v12/meeting-figs/repo-v12/analysis')
# fit() from emtp.py without pandas import: copy of its definition
def fit(x, y):
    xm, ym = x.mean(), y.mean()
    _, _, vt = np.linalg.svd(np.stack([x - xm, y - ym]).T, full_matrices=False)
    return vt[0, 1] / vt[0, 0]
MIN_PAIR_ROIS, CAP = 8, 2.0
PIPES = sys.argv[2].split(',') if len(sys.argv) > 2 else None
vals = collections.defaultdict(dict)   # (pipe, acq) -> {label: mean}
keep = lambda a: a.startswith('s004001-site4-skyra') or a.startswith('s002001-site2-')
with gzip.open('$EMTP_WORK/2026-10-27-v12/meeting-figs/repo-v12/data/regional_chi.csv.gz', 'rt') as f:
    for r in csv.DictReader(f):
        if keep(r['acquisition']) and (PIPES is None or r['pipeline'] in PIPES):
            vals[(r['pipeline'], r['acquisition'])][str(r['label'])] = float(r['mean_ppm'])
for r in csv.DictReader(open(sys.argv[1])):
    vals[(r['pipeline'], r['acquisition'])][str(r['label'])] = float(r['mean_ppm'])
pipes = sorted({p for p, a in vals if any(a2.endswith(x) for (p2, a2) in vals if p2 == p for x in ('',))})
pilot_pipes = sorted({r['pipeline'] for r in csv.DictReader(open(sys.argv[1]))})

def pair(p, ax, ay):
    vx, vy = vals.get((p, ax)), vals.get((p, ay))
    if not vx or not vy: return None
    c = sorted(set(vx) & set(vy))
    if len(c) < MIN_PAIR_ROIS: return None
    x = np.array([vx[k] for k in c]); y = np.array([vy[k] for k in c])
    a = fit(x, y)
    return a if abs(a - 1) <= CAP else None

def summ(p, pairs):
    s = [pair(p, x, y) for x, y in pairs]; ok = [v for v in s if v is not None]
    if not ok: return '–'
    return f"{100*np.median(np.abs(np.array(ok)-1)):.1f} ({np.median(ok):.3f}, n={len(ok)}/{len(s)})"

R = (1, 2, 3)
def A(sc, prot, k): return f"{sc}-{prot}-run{k}"
print("### V1 (s004001 site4-skyra): median |a−1| % (median slope, n pairs ok/planned)\n")
print("| Pipeline | sim2mm k vs real local k | real local k vs bridge k | sim2mm k vs bridge j≠k | local test-retest | bridge test-retest |")
print("|---|---|---|---|---|---|")
s = 's004001-site4-skyra'
for p in pilot_pipes:
    print(f"| {p} | " + " | ".join([
        summ(p, [(A(s,'local',k), A(s,'sim2mm',k)) for k in R]),
        summ(p, [(A(s,'bridge',k), A(s,'local',k)) for k in R]),
        summ(p, [(A(s,'bridge',j), A(s,'sim2mm',k)) for k in R for j in R if j != k]),
        summ(p, [(A(s,'local',i), A(s,'local',j)) for i, j in itertools.combinations(R, 2)]),
        summ(p, [(A(s,'bridge',i), A(s,'bridge',j)) for i, j in itertools.combinations(R, 2)]),
    ]) + " |")
print("\n### V3 (s002001 site2 prisma/cimax/skyra pooled)\n")
print("| Pipeline | simse17 k vs bridge j≠k | real local k vs bridge k | local1mm k vs bridge k | local1mm k vs simse17 k | bridge test-retest |")
print("|---|---|---|---|---|---|")
scs = [f's002001-site2-{x}' for x in ('prisma', 'cimax', 'skyra')]
for p in pilot_pipes:
    print(f"| {p} | " + " | ".join([
        summ(p, [(A(s,'bridge',j), A(s,'simse17',k)) for s in scs for k in R for j in R if j != k]),
        summ(p, [(A(s,'bridge',k), A(s,'local',k)) for s in scs for k in R]),
        summ(p, [(A(s,'bridge',k), A(s,'local1mm',k)) for s in scs for k in R]),
        summ(p, [(A(s,'simse17',k), A(s,'local1mm',k)) for s in scs for k in R]),
        summ(p, [(A(s,'bridge',i), A(s,'bridge',j)) for s in scs for i, j in itertools.combinations(R, 2)]),
    ]) + " |")
