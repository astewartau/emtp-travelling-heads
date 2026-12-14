import pandas as pd, numpy as np, json
G=pd.read_pickle('regions.pkl'); G=G[G.subject!='mgh']
P=pd.read_pickle('pipes.pkl'); S=pd.read_pickle('pipes_sim.pkl')
P=P.join(S[['xsim','nrmse','nrmse_dgm','dgm_linearity']])
ST=['Pallidum','Putamen','Caudate','Thalamus']
G=G[G.pl.isin(P[P.n==3].index)]
# condition = subject x scanner x protocol; average runs first
C=G.groupby(['pl','subject','scanner','protocol'])[ST].mean().reset_index()
R=G.groupby(['pl','subject','scanner','protocol'])[ST].std().groupby('pl').median()   # retest SD per pipeline
multi=C.groupby(['pl','subject','protocol'])[ST].std().dropna()                        # scanner SD within subject
SC=multi.groupby('pl').median()
# per-pipeline relative scanner SD (% of the pipeline's own pallidum level) to remove trivial scale
LV=C.groupby('pl')[ST].median()
print('== A. Per-pipeline effects (ppb): percentiles across 624 pipelines')
for s in ST:
    q=lambda x: [round(x.quantile(p),1) for p in (.1,.5,.9)]
    print(f'{s:9s} retest p10/50/90 {q(R[s])}  scanner {q(SC[s])}  scanner%level {[round(100*v,1) for v in (SC[s]/LV[s].abs()).quantile([.1,.5,.9])]}')
P['sc_pal']=SC.Pallidum; P['rt_pal']=R.Pallidum; P['lvl_pal']=LV.Pallidum
P.to_pickle('pipes_full.pkl')
def classstats(name, idx):
    c=C[C.pl.isin(idx)]
    btw=c.groupby(['subject','scanner','protocol'])[ST].std().median()
    # scale-normalised: divide each pipeline by its own fitted scale vs class consensus
    cons=c.groupby(['subject','scanner','protocol'])[ST].median()
    k=c.set_index(['pl','subject','scanner','protocol'])[ST]
    ratios={}
    for pl,g in k.groupby(level=0):
        x=cons.loc[g.index.droplevel(0)].values.ravel(); y=g.values.ravel(); m=np.isfinite(x)&np.isfinite(y)
        ratios[pl]=(x[m]@y[m])/(x[m]@x[m])
    kn=k.div(pd.Series(ratios),axis=0,level=0)
    btwn=kn.groupby(level=[1,2,3]).std().median()
    sc=SC.loc[SC.index.intersection(idx)].median()
    lvl=c.groupby('pl').Pallidum.median()
    r=pd.Series(ratios)
    print(f'\n== {name}: {len(idx)} pipelines | pallidum level p10/50/90 {lvl.quantile([.1,.5,.9]).round(0).tolist()} | scale factor p10/90 {r.quantile([.1,.9]).round(2).tolist()}')
    print(pd.DataFrame({'between-pipeline':btw,'between after scale':btwn,'scanner (per pipe)':sc,'retest':R.loc[R.index.intersection(idx)].median()}).T.round(1).to_string())
three=P[P.n==3]
classstats('ALL 3-step', three.index)
classstats('Top-quartile scanner agreement (IS)', three[three.IS<=three.IS.quantile(.25)].index)
acc=three[(three.dgm_linearity<=0.10)]
classstats('Sim-accurate DGM (dgm_linearity<=0.10)', acc.index)
both=three[(three.dgm_linearity<=0.15)&(three.IS<=three.IS.median())&(three.xsim>=three.xsim.median())]
classstats('Accurate (DGM<=.15, xSIM>=median) AND reproducible (IS<=median)', both.index)
sharpfam=three[three.bfr.isin(['sharp-qsmrs','resharp-qsmrs','vsharp-qsmrs','vsharp-sti','ismv-qsmrs'])&three.dip.isin(['rts-qsmrs','tv-qsmrs','fansi-nltv-qsmrs','fansi-nltgv-qsmrs','hdqsm-qsmrs','whqsm-qsmrs','medi-qsmrs','l1qsm-qsmrs','amp-pe-qsmrs','heidi-qsmrs','ilsqr-sti','ndi-qsmrs'])]
classstats('SMV-family BFR x regularised classical dipoles', sharpfam.index)
for d in ('whqsm-qsmrs','rts-qsmrs','qsmnet'):
    classstats(f'single dipole {d} (vary fm+bfr)', three[three.dip==d].index)
for b in ('sharp-qsmrs','pdf-qsmrs'):
    classstats(f'single bfr {b} (vary fm+dip)', three[three.bfr==b].index)
