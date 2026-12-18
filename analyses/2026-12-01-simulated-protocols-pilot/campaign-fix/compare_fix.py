"""Compare the _valid_mask-fix rerun (runs-fix-*.json ROI stats) with the stored results. Aggregates only.
usage: compare_fix.py RUNS_DIR"""
import sys, json, glob, csv, gzip, collections
import numpy as np
D = '$EMTP_WORK/2026-10-27-v12/meeting-figs/repo-v12/data/regional_chi.csv.gz'
SIM = '$EMTP_WORK/2026-12-01-simprot-pilot/campaign/sim_rois.csv'
DEEP = {'11': 'L caud', '50': 'R caud', '12': 'L put', '51': 'R put', '13': 'L pall', '52': 'R pall', '10': 'L thal', '49': 'R thal'}
new, status = {}, collections.Counter()
for f in sorted(glob.glob(sys.argv[1] + '/runs-fix-*.json')):
    for r in json.load(open(f)):
        p, a = r.get('pipeline') or r.get('slug'), r.get('phantom'); status[(a.split('-')[-2], r.get('status'))] += 1
        for lab, v in (r.get('rois') or {}).items(): new[(p, a, str(lab))] = float(v)
want = {(p, a) for p, a, _ in new}
old = {}
for r in csv.DictReader(open(SIM)):
    if (r['pipeline'], r['acquisition']) in want: old[(r['pipeline'], r['acquisition'], r['label'])] = float(r['mean_ppm'])
with gzip.open(D, 'rt') as fh:
    for r in csv.DictReader(fh):
        if (r['pipeline'], r['acquisition']) in want: old[(r['pipeline'], r['acquisition'], r['label'])] = float(r['mean_ppm'])
print('status', dict(status))
kind = lambda a: a.split('-')[-2]
groups = collections.defaultdict(list)
for k, v in new.items():
    if k in old: groups[kind(k[1])].append((k, 1e3 * (v - old[k])))
missing = collections.Counter(kind(a) for p, a in want if not any((p, a, l) in old for l in DEEP))
print('pairs without stored values', dict(missing))
for g, xs in sorted(groups.items()):
    d = np.array([x for _, x in xs]); dd = np.array([x for k, x in xs if k[2] in DEEP])
    nz = int((np.abs(d) > 1e-6).sum())
    print(f'{g}: {len(d)} ROI values, {nz} changed; |Δ| max {np.abs(d).max():.3f} ppb; deep-GM Δ median {np.median(dd):+.2f}, '
          f'mean {dd.mean():+.2f}, 5–95 % {np.percentile(dd,5):+.2f}…{np.percentile(dd,95):+.2f}, max |Δ| {np.abs(dd).max():.1f} ppb')
json.dump({f'{p}|{a}|{l}': v for (p, a, l), v in new.items()}, open('fix_rois.json', 'w'))
