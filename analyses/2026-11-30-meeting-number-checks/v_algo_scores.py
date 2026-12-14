# Independent re-derivation of decision 251's scores (verification only; does not use goodset.py, extract_qsmci.py
# or anything in all542/goodalgo): read QSM-CI results/index.json at a ref, keep simulation runs on the `sim` phantom
# that start from the simulated data (stage field-mapping* or end-to-end, not the gt field map), name each by its run
# id chain, then score every pipeline of the 543 by its algorithm combination (tags stripped); toolbox chains take
# the original toolbox's chain.
import json, subprocess
from pathlib import Path
import numpy as np
SETL = sorted(set(l.strip() for l in open(Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/final/final_set.txt') if l.strip())
              | {'romeo-qsmrs+vsharp-qsmrs+heidi-qsmrs.parity'})
TOOL = {'fit-ppm-complex-qsmrs.parity+pdf-qsmrs+medi-qsmrs': 'fit-ppm-complex-cornell+pdf-cornell+medi-cornell',
        'fit-ppm-complex-qsmrs.parity+tfi-qsmrs.parity': 'fit-ppm-complex-cornell+tfi-cornell',
        'laplacian-qsmrs.sti+vsharp-qsmrs+ilsqr-qsmrs': 'laplacian-sti+vsharp-sti+ilsqr-sti',
        'laplacian-qsmrs.sti+vsharp-qsmrs+star-qsmrs': 'laplacian-sti+vsharp-sti+star-sti',
        'laplacian-qsmrs.qsmart+qsmart-qsmrs.parity': 'qsmart-matlab'}
def sim(ref):
    idx = json.loads(subprocess.check_output(['git', '-C', str(Path.home()/'code/QSM-CI'), 'show', f'{ref}:results/index.json']))
    out = {}
    for r in idx['runs']:
        if (r.get('track'), r.get('phantom'), r.get('status')) != ('sim', 'sim', 'ok'): continue
        st = r.get('stage') or ''
        if not (st.startswith('field-mapping') or st == 'end-to-end'): continue
        if (r.get('combo') or {}).get('field_mapping') == 'gt': continue
        rid = r['id']
        for suf in ('-cmp', '-iso'):
            if rid.endswith(suf):
                ch = rid[:-len(suf)].replace('~', '+')
                if ch not in out or r.get('mode') == 'composed':
                    out[ch] = (r.get('metrics') or {}).get('xsim')
    return out
def scores(ref):
    s = sim(ref)
    key = lambda p: TOOL.get(p, '+'.join(x.split('.')[0] for x in p.split('+')))
    return {p: s.get(key(p)) for p in SETL}
def good(ref, q=0.9):
    sc = {p: v for p, v in scores(ref).items() if v is not None}
    t = np.quantile(list(sc.values()), q)
    return sorted(p for p, v in sc.items() if v >= t), sc
if __name__ == '__main__':
    for ref in ('e7e2043', '8524cef'):
        g, sc = good(ref)
        print(ref, 'scored', len(sc), 'good', len(g), 'unscored', sorted(set(SETL) - set(sc)))
