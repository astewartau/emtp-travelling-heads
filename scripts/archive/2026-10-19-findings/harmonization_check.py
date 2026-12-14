import pandas as pd, numpy as np, itertools
D='export/qsmci_travelling_heads_results'
reg=pd.read_csv(f'{D}/regional_chi_ppb.csv'); summ=pd.read_csv(f'{D}/pipeline_summary.csv')
three=summ[summ.n_steps==3]; sc=three[three.challenge2_xsim_full_pipeline.notna()]
top=set(sc[sc.challenge2_xsim_full_pipeline>=sc.challenge2_xsim_full_pipeline.quantile(.9)].pipeline)
allp=set(three.pipeline)
DGM=['Pallidum','Putamen','Caudate','Thalamus']
r=reg[reg.pipeline.isin(allp)]
# ---------- A: reliability across scanners ----------
cond=r.groupby(['pipeline','protocol','subject','scanner'])[DGM].mean()
rows=[]
for (pl,pr),g in cond.groupby(level=[0,1]):
    g=g.droplevel([0,1])
    multi=[s for s in g.index.get_level_values(0).unique() if (g.loc[s].shape[0]>1)]
    vs=pd.concat([g.loc[s].var(ddof=1) for s in multi],axis=1).mean(axis=1)          # within-subject between-scanner variance
    site1=g.xs('site1-achieva',level='scanner')
    vb=site1.var(ddof=1)                                                                 # between-subject variance (5 subjects, one scanner)
    rows.append(dict(pipeline=pl,protocol=pr,**{f'icc_{k}':vb[k]/(vb[k]+vs[k]) for k in DGM},**{f'infl_{k}':1+vs[k]/vb[k] for k in DGM}))
A=pd.DataFrame(rows)
print('== A. ICC across scanners (median over pipelines); sample-size inflation = 1 + scanner var / between-subject var')
for name,sel in (('all',allp),('top10',top)):
    for pr in ('bridge','local'):
        a=A[A.pipeline.isin(sel)&(A.protocol==pr)]
        print(f'  {name:5s} {pr:6s} ICC', {k:round(a[f"icc_{k}"].median(),2) for k in DGM}, ' inflation', {k:round(a[f"infl_{k}"].median(),2) for k in DGM})
# ---------- B: does a bridge-measured scanner difference correct the local scans? (same subject) ----------
runs=r.set_index(['pipeline','subject','protocol','scanner','run'])[DGM].sort_index()
recs=[]
subj_sc=r.groupby('subject').scanner.unique()
for pl in sorted(allp):
    R=runs.loc[pl]
    for s,scs in subj_sc.items():
        if len(scs)<2: continue
        for s1,s2 in itertools.combinations(sorted(scs),2):
            try:
                dB=(R.loc[(s,'bridge',s2)]-R.loc[(s,'bridge',s1)])   # runs x regions
                dL=(R.loc[(s,'local',s2)]-R.loc[(s,'local',s1)])
            except KeyError: continue
            if dB.isna().any().any() or dL.isna().any().any() or len(dL)<3: continue
            mB=dB.mean()
            for k in dL.index:
                d=dL.loc[k]; ceil=d-dL.drop(k).mean()
                recs.append(dict(pipeline=pl,subject=s,pair=f'{s1}|{s2}',run=k,
                    none=np.sqrt((d**2).mean()), bridge_cal=np.sqrt(((d-mB)**2).mean()), ceiling=np.sqrt((ceil**2).mean()),
                    pall_none=abs(d['Pallidum']),pall_bridge=abs(d['Pallidum']-mB['Pallidum'])))
B=pd.DataFrame(recs)
print('\n== B. local inter-scanner difference, RMS over 4 deep-grey regions (ppb); median over pipeline x subject x scanner pair x run')
for name,sel in (('all',allp),('top10',top)):
    b=B[B.pipeline.isin(sel)]
    print(f'  {name:5s} n={len(b):6d}  no correction {b.none.median():.1f}  bridge-calibrated (same subject) {b.bridge_cal.median():.1f}  ceiling (other local runs) {b.ceiling.median():.1f}  | bridge helps in {100*(b.bridge_cal<b.none).mean():.0f}% of cases')
# ---------- C: calibration from another subject (only MR750-Prisma has two subjects) ----------
pair=('site5-mr750','site5-prisma'); subs=['s005001','s005002']; rc=[]
for pl in sorted(allp):
    R=runs.loc[pl]; d={}
    try:
        for s in subs:
            for pr in ('bridge','local'):
                d[(s,pr)]=R.loc[(s,pr,pair[1])]-R.loc[(s,pr,pair[0])]
    except KeyError: continue
    if any(v.isna().any().any() for v in d.values()): continue
    for s in subs:
        o=[x for x in subs if x!=s][0]
        for pr in ('bridge','local'):
            for k in d[(s,pr)].index:
                x=d[(s,pr)].loc[k]
                rc.append(dict(pipeline=pl,subject=s,protocol=pr,none=np.sqrt((x**2).mean()),
                    other_subject_same_protocol=np.sqrt(((x-d[(o,pr)].mean())**2).mean()),
                    other_subject_bridge=np.sqrt(((x-d[(o,'bridge')].mean())**2).mean()),
                    own_other_runs=np.sqrt(((x-d[(s,pr)].drop(k).mean())**2).mean())))
C=pd.DataFrame(rc)
print('\n== C. GE MR750 vs Siemens Prisma (2 subjects): correction estimated from the OTHER subject; RMS over 4 deep-grey regions (ppb)')
for name,sel in (('all',allp),('top10',top)):
    for pr in ('bridge','local'):
        c=C[C.pipeline.isin(sel)&(C.protocol==pr)]
        print(f'  {name:5s} {pr:6s} none {c.none.median():.1f}  other subject same protocol {c.other_subject_same_protocol.median():.1f}  other subject bridge {c.other_subject_bridge.median():.1f}  own other runs (ceiling) {c.own_other_runs.median():.1f}')
# subject-scanner cells per protocol (design saturation)
cells=r.drop_duplicates(['subject','scanner']).shape[0]
print('\nsubject-scanner cells:',cells,'| subjects 6 + scanner effects 5 = 11 parameters per region and protocol')
