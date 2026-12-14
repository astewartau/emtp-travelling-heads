# Independent re-derivation from QSM-CI v12.2 pair fits (repro.json/.bin). Written for verification only.
import json, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import binom
F = Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/final'
idx = json.load(open(F/'repro.json'))
S, P = idx['fits']['shape']
def field(fname, fields, name):
    raw = np.fromfile(F/fname, dtype='<f4'); i = fields.index(name); n = S*P
    return raw[i*n:(i+1)*n].reshape(S, P)
slope = field('repro_fits.bin', ['slope','ba_bias_ppm'], 'slope').astype(float)
nroi = field('repro_fits_extra.bin', ['intercept_ppm','pearson_r','ba_loa_ppm','n_rois'], 'n_rois')
pipes = idx['pipelines']
bad = ~np.isfinite(slope) | (abs(slope-1) > 2) | (nroi < 8)
pi = {p:i for i,p in enumerate(pipes)}
for p, rr in idx['rejected'].items():
    for r in rr: bad[pi[p], r['pair']] = True
slope[bad] = np.nan
# set
setl = [l.strip() for l in open(Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/final/final_set.txt') if l.strip()]
setl = sorted(set(setl) | {'romeo-qsmrs+vsharp-qsmrs+heidi-qsmrs.parity'})
print('set size', len(setl), 'all in fits', all(p in pi for p in setl))
# good set from v11 scores
sc = pd.read_csv(Path.home()/'code/emtp-travelling-heads/data/pipelines.csv').set_index('pipeline').challenge2_xsim_full_pipeline
sc = sc[sc.index.isin(setl)].dropna()
good = sorted(sc.index[sc >= sc.quantile(0.9)])
print('scored', len(sc), 'good', len(good))
g2 = sorted((Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/all542/good.txt').read_text().split())
print('good == all542/good.txt', good == g2)
# sensitivity: v12.2 scores
sc2 = pd.read_csv(Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/repo-v12/data/pipelines.csv').set_index('pipeline').challenge2_xsim_full_pipeline
sc2 = sc2[sc2.index.isin(setl)].dropna(); good2 = sorted(sc2.index[sc2 >= sc2.quantile(0.9)])
print('v12.2-score good', len(sc2), len(good2))
acq = idx['acquisitions']; pr = pd.DataFrame(idx['pairs']); pr['pair'] = range(len(pr))
for s in 'ab':
    for k in ('subject','scanner','protocol','run'): pr[f'{k}_{s}'] = [acq[x][k] for x in pr[s]]
rows = []
for p in setl:
    v = slope[pi[p]]
    rows.append(pd.DataFrame({'pipeline': p, 'pair': np.arange(P), 'slope': v}))
d = pd.concat(rows).dropna().merge(pr, on='pair')
d['dev'] = (d.slope-1).abs()
d['prot'] = np.where(d.protocol_a == d.protocol_b, d.protocol_a, 'lvb')
def M(x, col='dev'): return 100*x.groupby('pipeline')[col].median().median()
tr, isc, ip = (d[d['class']==c] for c in ('test_retest','inter_scanner','inter_protocol'))
out = {}
out['isc_all'] = M(isc); out['isc_bridge'] = M(isc[isc.prot=='bridge']); out['isc_local'] = M(isc[isc.prot=='local'])
out['tr_bridge'] = M(tr[tr.prot=='bridge']); out['tr_local'] = M(tr[tr.prot=='local'])
no1 = tr[(tr.run_a!='run1') & (tr.run_b!='run1')]
out['tr_bridge_no1'] = M(no1[no1.prot=='bridge']); out['tr_local_no1'] = M(no1[no1.prot=='local'])
out['lvb'] = M(ip)
G = set(good)
gg = lambda x: x[x.pipeline.isin(G)]
out['good_isc_all']=M(gg(isc)); out['good_isc_b']=M(gg(isc[isc.prot=='bridge'])); out['good_isc_l']=M(gg(isc[isc.prot=='local']))
out['good_tr_b']=M(gg(tr[tr.prot=='bridge'])); out['good_tr_l']=M(gg(tr[tr.prot=='local'])); out['good_lvb']=M(gg(ip))
DIFF = ['site2-prisma','site2-cimax','site2-skyra','site4-skyra','site5-prisma']
def matched(x):
    m = x.pivot_table(index=['pipeline','subject_a','scanner_a','scanner_b','run_a','run_b'], columns='prot', values='dev').dropna()
    per = m.groupby('pipeline').median()
    return round(100*per.bridge.median(),2), round(100*per.local.median(),2), round(100*(per.bridge<per.local).mean(),1), m.reset_index()[['scanner_a','scanner_b']].drop_duplicates().shape[0], m.reset_index().subject_a.nunique()
dif = isc[isc.scanner_a.isin(DIFF) | isc.scanner_b.isin(DIFF)]
out['diff_all'] = matched(dif); out['diff_good'] = matched(gg(dif))
out['diff_all_no2001'] = matched(dif[dif.subject_a!='s002001']); out['diff_good_no2001'] = matched(gg(dif[dif.subject_a!='s002001']))
for s in sorted(dif.subject_a.unique()): out[f'diff_all_no_{s}'] = matched(dif[dif.subject_a!=s])
out['allpairs_no2001'] = matched(isc[isc.subject_a!='s002001'])
ipd = ip[ip.scanner_a.isin(DIFF)]; trd = tr[tr.scanner_a.isin(DIFF)]
out['lvb_diff'] = (M(ipd), M(trd), ipd.groupby('pipeline').slope.median().median())
s2 = tr[tr.scanner_a.str.startswith('site2')]
out['tr_site2_bridge_local'] = (M(s2[s2.prot=='bridge']), M(s2[s2.prot=='local']))
# site2 fail on good
def fail(goodset):
    x = ip[ip.scanner_a.str.startswith('site2') & ip.pipeline.isin(goodset)]
    per = x.groupby(['pipeline','scanner_a']).slope.median().unstack(); mx = per.max(axis=1); b = mx[mx>1.2]
    return len(b), round(b.min(),3), round(b.max(),3), len(per)
out['site2_fail_good'] = fail(G); out['site2_fail_good_v122'] = fail(set(good2))
# vendor test-retest
V = {'site1-achieva':'Philips','site1-elition':'Philips','site4-skyra':'Siemens','site5-mr750':'GE','site5-prisma':'Siemens','site6-ingenia':'Philips','site2-prisma':'Siemens','site2-cimax':'Siemens','site2-skyra':'Siemens','site3-mr750w':'GE','site3-prisma':'Siemens'}
out['tr_vendor'] = {v: round(M(tr[tr.scanner_a.map(V)==v]),2) for v in ('Philips','Siemens','GE')}
iv = isc.assign(vg=[' vs '.join(sorted([V[a],V[b]])) + (', same' if a.split('-')[0]==b.split('-')[0] else '') for a,b in zip(isc.scanner_a, isc.scanner_b)])
out['vendor'] = {k: (round(M(h[h.prot=='bridge']),2), round(M(h[h.prot=='local']),2), h[['scanner_a','scanner_b']].drop_duplicates().shape[0], h.subject_a.nunique()) for k,h in iv.groupby('vg')}
out['n_scanner_pairs'] = isc[['scanner_a','scanner_b']].drop_duplicates().shape[0]; out['n_isc_subjects']=isc.subject_a.nunique()
# #10 odd run (session-level median over pipelines of per-pipeline median? pair-level: one value per pipeline per pair)
t = tr.assign(rp=tr.run_a+'-'+tr.run_b).groupby(['prot','subject_a','scanner_a','rp']).dev.median().unstack()  # median over pipelines
def odd(r):
    a,b,c = r['run1-run2'], r['run1-run3'], r['run2-run3']
    return 'run1' if (a>c and b>c) else ('run2' if (a>b and c>b) else 'run3')
o = t.apply(odd, axis=1).groupby(level='prot').value_counts().unstack().fillna(0)
print(o); nb = int(o.loc['bridge'].sum())
out['odd_bridge_run1'] = (int(o.loc['bridge','run1']), nb, round(binom.sf(o.loc['bridge','run1']-1, nb, 1/3),4))
out['odd_local_run1'] = int(o.loc['local','run1'])
byrp = tr.assign(rp=tr.run_a+'-'+tr.run_b).groupby(['prot','rp','pipeline']).dev.median().groupby(['prot','rp']).median()*100
out['by_run_pair'] = byrp.round(2).to_dict()
# toolbox numbers (#11) per pipeline
for p in ['romeo-qsmrs+vsharp-qsmrs+ilsqr-qsmrs']:
    pass
for k,v in out.items(): print(k, v if not isinstance(v,float) else round(v,2))
pass
