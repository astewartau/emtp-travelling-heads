"""Per-pipeline deep-GM delta (fix - stored), simse17 and locals. Aggregates only."""
import json, csv, gzip, collections, numpy as np
D = '$EMTP_WORK/2026-10-27-v12/meeting-figs/repo-v12/data/regional_chi.csv.gz'
SIM = '$EMTP_WORK/2026-12-01-simprot-pilot/campaign/sim_rois.csv'
DEEP = {'11','50','12','51','13','52','10','49'}
new = {tuple(k.split('|')): v for k, v in json.load(open('fix_rois.json')).items()}
want = {(p, a) for p, a, _ in new}
old = {}
for src in (csv.DictReader(open(SIM)), csv.DictReader(gzip.open(D, 'rt'))):
    for r in src:
        if (r['pipeline'], r['acquisition']) in want: old[(r['pipeline'], r['acquisition'], r['label'])] = float(r['mean_ppm'])
for kind in ('simse17', 'local', 'simde'):
    g = collections.defaultdict(list); ga = collections.defaultdict(list)
    for k, v in new.items():
        if k[1].split('-')[-2] != kind or k not in old: continue
        d = 1e3 * (v - old[k]); ga[k[0]].append(d)
        if k[2] in DEEP: g[k[0]].append(d)
    print(f'\n== {kind}: pipeline | deep-GM Δ median | mean | max|Δ| | all-ROI share changed >0.5 ppb')
    for p in sorted(g, key=lambda p: -np.mean(g[p])):
        d = np.array(g[p]); a = np.array(ga[p])
        print(f'{p:60s} {np.median(d):+6.2f} {d.mean():+6.2f} {np.abs(d).max():6.1f} {(np.abs(a)>0.5).mean():5.0%}')
