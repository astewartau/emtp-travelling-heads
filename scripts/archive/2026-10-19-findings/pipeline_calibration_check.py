import pandas as pd, numpy as np
D='export/qsmci_travelling_heads_results'
reg=pd.read_csv(f'{D}/regional_chi_ppb.csv'); summ=pd.read_csv(f'{D}/pipeline_summary.csv')
three=summ[summ.n_steps==3]; sc=three[three.challenge2_xsim_full_pipeline.notna()]
top=set(sc[sc.challenge2_xsim_full_pipeline>=sc.challenge2_xsim_full_pipeline.quantile(.9)].pipeline)
allp=set(three.pipeline)
DGM=['Pallidum','Putamen','Caudate','Thalamus']; K=['subject','scanner','protocol','run']
def spread(df,col):
    w=df.pivot_table(index=['pipeline']+K,columns='region',values=col).reset_index()
    rescan=w.groupby(['pipeline','subject','scanner','protocol'])[DGM].std().groupby('pipeline').median().median()
    cond=w.groupby(['pipeline','subject','scanner','protocol'])[DGM].mean().reset_index()
    g=cond.groupby(['pipeline','subject','protocol'])[DGM]; sd=g.std(); n=g.count()
    scanner=sd[n.Pallidum>1].groupby('pipeline').median().median()
    pipe=cond.groupby(['subject','scanner','protocol'])[DGM].std().median()
    site1=cond[(cond.scanner=='site1-achieva')&(cond.protocol=='bridge')]
    people=site1.groupby('pipeline')[DGM].std().median()
    return pd.DataFrame(dict(rescan=rescan,scanner=scanner,pipelines=pipe,people=people)).T
for name,sel in (('ALL three-step',allp),('CHALLENGE 2.0 TOP 10%',top)):
    r=reg[reg.pipeline.isin(sel)]
    L=r.melt(id_vars=['pipeline']+K,value_vars=DGM,var_name='region',value_name='chi').dropna()
    L['ref']=L.groupby(K+['region']).chi.transform('median')        # consensus: median over pipelines, per scan and region
    parts=[]
    for s in sorted(L.subject.unique()):                            # calibration learned without the test subject
        tr=L[L.subject!=s]; te=L[L.subject==s].copy()
        g=tr.assign(xy=tr.chi*tr.ref,xx=tr.chi**2).groupby('pipeline')[['xy','xx']].sum()
        te['scale']=te.chi*te.pipeline.map(g.xy/g.xx)
        t=tr.assign(xx=tr.chi**2,xy=tr.chi*tr.ref).groupby(['pipeline','region'])
        S=t[['chi','ref','xx','xy']].sum(); n=t.size()
        a=(S.xy-S.chi*S.ref/n)/(S.xx-S.chi**2/n); b=(S.ref-a*S.chi)/n
        idx=pd.MultiIndex.from_arrays([te.pipeline,te.region])
        te['linear']=a.reindex(idx).values*te.chi.values+b.reindex(idx).values
        parts.append(te)
    T=pd.concat(parts)
    print(f'\n######## {name} ({len(sel)} pipelines) — SD in ppb')
    for col,label in (('chi','no calibration'),('scale','one scale factor per pipeline (leave-one-subject-out)'),('linear','slope + offset per pipeline and region (leave-one-subject-out)')):
        print(f'-- {label}'); print(spread(T,col).round(1).to_string())
    Cn=L.drop_duplicates(K+['region']).assign(pipeline='consensus')
    print('-- consensus map (median over these pipelines), treated as one pipeline'); print(spread(Cn,'ref').drop('pipelines').round(1).to_string())
