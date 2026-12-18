"""Site-2 real single-echo locals: published v12 ROMEO-chain values vs the fix rerun, and ROMEO−Laplacian gap
(same BFR+dipole) before/after. Deep GM (8 labels), ppb. Aggregates only."""
import json, csv, gzip, collections, numpy as np
D = '$EMTP_WORK/2026-10-27-v12/meeting-figs/repo-v12/data/regional_chi.csv.gz'
DEEP = {'11','50','12','51','13','52','10','49'}
new = {tuple(k.split('|')): v for k, v in json.load(open('fix_rois.json')).items() if '-local-run' in k}
acqs = {a for _, a, _ in new}
pub = {}
with gzip.open(D, 'rt') as fh:
    for r in csv.DictReader(fh):
        if r['acquisition'] in acqs and r['label'] in DEEP: pub[(r['pipeline'], r['acquisition'], r['label'])] = float(r['mean_ppm'])
pipes = sorted({p for p, _, _ in new})
print('locals:', sorted(acqs))
print('published ROMEO-chain pipelines on these locals:', len({p for p, a, l in pub if p.startswith('romeo-qsmrs')}), '; rerun:', len(pipes))
allD = []; byacq = collections.defaultdict(list)
for k, v in new.items():
    if k[2] in DEEP and k in pub: d = 1e3*(v-pub[k]); allD.append(d); byacq[k[1]].append(d)
allD = np.array(allD)
print(f'all deep-GM values: Δ median {np.median(allD):+.2f}, mean {allD.mean():+.2f}, 5–95 % {np.percentile(allD,5):+.1f}…{np.percentile(allD,95):+.1f}, '
      f'|Δ|>5 ppb {(np.abs(allD)>5).mean():.0%}, max |Δ| {np.abs(allD).max():.1f}')
for a, d in sorted(byacq.items()): print(f'  {a}: mean {np.mean(d):+.2f}, median {np.median(d):+.2f}')
print('\nROMEO − Laplacian gap, same BFR+dipole, deep GM mean (ppb): published -> fix')
gb, ga = [], []
for p in pipes:
    lp = p.replace('romeo-qsmrs+', 'laplacian-qsmrs+', 1)
    b, f = [], []
    for a in acqs:
        for l in DEEP:
            if (lp, a, l) in pub and (p, a, l) in pub and (p, a, l) in new:
                b.append(1e3*(pub[(p,a,l)]-pub[(lp,a,l)])); f.append(1e3*(new[(p,a,l)]-pub[(lp,a,l)]))
    if b:
        gb.append(np.mean(b)); ga.append(np.mean(f)); print(f'  {p:55s} {np.mean(b):+6.2f} -> {np.mean(f):+6.2f}  (n={len(b)})')
print(f'over {len(gb)} chains with a Laplacian twin: median gap {np.median(gb):+.2f} -> {np.median(ga):+.2f} ppb')
