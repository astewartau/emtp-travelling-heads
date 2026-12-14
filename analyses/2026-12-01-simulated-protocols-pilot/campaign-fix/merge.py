"""sim_rois.csv with the fix rerun's values swapped in (simse17 ROMEO chains; simde fit-ppm-complex chains). Aggregates only."""
import csv, json, glob, collections
SIM = '$EMTP_WORK/2026-12-01-simprot-pilot/campaign/sim_rois.csv'
new = collections.defaultdict(dict)
for f in glob.glob('runs/runs-fix-*.json'):
    for r in json.load(open(f)):
        p, a = r.get('pipeline') or r.get('slug'), r['phantom']; kind = a.split('-')[-2]
        if (kind == 'simse17' and p.startswith('romeo-qsmrs')) or (kind == 'simde' and p.startswith('fit-ppm-complex')):
            if r.get('rois'): new[(p, a)] = r['rois']
rows = [r for r in csv.DictReader(open(SIM)) if (r['pipeline'], r['acquisition']) not in new]
n_old = sum(1 for r in csv.DictReader(open(SIM)))
for (p, a), rois in new.items():
    rows += [dict(pipeline=p, acquisition=a, label=str(l), mean_ppm=f'{float(v):.6f}') for l, v in rois.items()]
with open('sim_rois_fix.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, ['pipeline', 'acquisition', 'label', 'mean_ppm']); w.writeheader(); w.writerows(rows)
print('replaced', len(new), 'pipeline×acq;', collections.Counter(a.split('-')[-2] for _, a in new), 'rows', n_old, '->', len(rows))
