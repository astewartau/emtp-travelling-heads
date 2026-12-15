import json, sys, statistics as st, collections, math
sys.path.insert(0, '$HOME/code/QSM-CI/scripts')
from repro_format import read_columns
from pathlib import Path
p = Path('$HOME/work/projects/emtp/work/2026-11-20-emtp-updateB/repro.json')
d = json.loads(p.read_text()); cols = read_columns(p, d['fits'], ['slope'])['slope']
P = d['pipelines']; pairs = d['pairs']; n = len(pairs); idx = {q: i for i, q in enumerate(P)}
DIPS = ['rts-qsmrs', 'tv-qsmrs', 'star-qsmrs', 'lsqr-qsmrs', 'tkd-qsmrs', 'nltv-qsmrs', 'tikhonov-qsmrs', 'ilsqr-qsmrs']
VARS = {'ih': ['iharperella-qsmrs', 'iharperella-qsmrs.erode1', 'iharperella-qsmrs.erode3'],
        'h': ['harperella-qsmrs', 'harperella-qsmrs.erode3']}
acq = d['acquisitions']
res = collections.defaultdict(dict)
for fam, vs in VARS.items():
  for fm in ('romeo-qsmrs', 'laplacian-qsmrs'):
    for v in vs:
      per = collections.defaultdict(list)
      for dp in DIPS:
        i = idx.get(f'{fm}+{v}+{dp}')
        if i is None: continue
        for j, pr in enumerate(pairs):
          if pr['class'] == 'test_retest': continue
          s = cols[i*n+j]
          if s != s: continue
          for a in (pr['a'], pr['b']): per[a].append(abs(s-1))
      for a, L in per.items(): res[a][(fam, fm[:3], v.split('.')[-1] if '.' in v else 'base')] = st.median(L)
keys = sorted({k for r in res.values() for k in r})
rows = []
for a in sorted(res):
  r = res[a]
  ihb = st.mean([r.get(('ih', f, 'base'), math.nan) for f in ('rom', 'lap')])
  hb = st.mean([r.get(('h', f, 'base'), math.nan) for f in ('rom', 'lap')])
  d3 = st.mean([r.get(('ih', f, 'erode3'), math.nan) - r.get(('ih', f, 'base'), math.nan) for f in ('rom', 'lap')])
  hd3 = st.mean([r.get(('h', f, 'erode3'), math.nan) - r.get(('h', f, 'base'), math.nan) for f in ('rom', 'lap')])
  rows.append((ihb+hb, a, ihb, hb, d3, hd3))
rows.sort(reverse=True)
print('acq  ih_base h_base d_ih_e3 d_h_e3')
for t, a, ihb, hb, d3, hd3 in rows: print(f'{a:42s} {100*ihb:5.1f} {100*hb:5.1f} {100*d3:+5.1f} {100*hd3:+5.1f}')
