"""LOSO robustness of the #14 bridge-vs-local inter-scanner comparison (reuses emtp/followup definitions)."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
REPO = Path.home() / 'code/emtp-travelling-heads'
sys.path.insert(0, str(REPO / 'analysis'))
import emtp

OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
fits = pd.read_csv(REPO / 'results/pair_fits.csv.gz', low_memory=False)
fits['excluded'] = fits.excluded.fillna('')
ok = fits[fits.excluded == ''].copy()

SIMILAR = sorted(set(ok.scanner_x) | set(ok.scanner_y)) 
SIMILAR = [s for s in SIMILAR if s not in emtp.DIFFERENT_LOCALS + emtp.BORDERLINE_LOCALS]
PIPES = {'all': sorted(ok.pipeline.unique()), 'top10': emtp.good_pipelines(emtp.GOOD_PIPELINE_FRACTION)}
extra = sys.argv[2:]  # optional: json file with {name: [pipelines]}
for e in extra:
    PIPES.update(json.loads(Path(e).read_text()))

def matched(d, split):
    isc = d[d.comparison == 'inter_scanner']
    if split == 'different':
        sc = emtp.DIFFERENT_LOCALS
        isc = isc[isc.scanner_x.isin(sc) | isc.scanner_y.isin(sc)]
    elif split == 'similar':
        isc = isc[isc.scanner_x.isin(SIMILAR) & isc.scanner_y.isin(SIMILAR)]
    key = ['pipeline', 'subject_x', 'scanner_x', 'scanner_y', 'run_x', 'run_y']
    m = isc.pivot_table(index=key, columns='protocol', values='abs_slope_dev').dropna()
    if m.empty or 'bridge' not in m or 'local' not in m:
        return None
    per = m.groupby('pipeline').median()
    return dict(bridge_pct=100 * per.bridge.median(), local_pct=100 * per.local.median(),
                bridge_minus_local_pct=100 * (per.bridge - per.local).median(),
                share_bridge_lower=(per.bridge < per.local).mean(),
                n_pipelines=len(per),
                n_scanner_pairs=len(set(zip(m.index.get_level_values('subject_x'), m.index.get_level_values('scanner_x'), m.index.get_level_values('scanner_y')))),
                n_subjects=m.index.get_level_values('subject_x').nunique(),
                subjects=','.join(sorted(m.index.get_level_values('subject_x').unique())))

subjects = sorted(ok.subject_x.unique())
rows = []
for pname, pipes in PIPES.items():
    d0 = ok[ok.pipeline.isin(pipes)]
    for split in ['different', 'similar', 'all_pairs']:
        for mode, subj in [('full', None)] + [('drop', s) for s in subjects] + [('only', s) for s in subjects]:
            d = d0 if subj is None else d0[d0.subject_x != subj] if mode == 'drop' else d0[d0.subject_x == subj]
            res = matched(d, split)
            if res is None:
                continue
            rows.append(dict(pipelines=pname, split=split, mode=mode, subject=subj or '', **res))
tab = pd.DataFrame(rows)
tab.to_csv(OUT / 'loso_bridge_vs_local.csv', index=False, float_format='%.4g')
pd.set_option('display.width', 250); pd.set_option('display.max_rows', 500)
print(tab.drop(columns='subjects').round(2).to_string())
