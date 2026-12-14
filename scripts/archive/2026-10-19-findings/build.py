import json, pandas as pd
d=json.load(open('repro_v10.json'))
acq=d['acquisitions']; comp=d['comparisons']
rows=[]
for pipe,node in d['pipelines'].items():
    for cls in ('test_retest','inter_scanner','inter_protocol'):
        for grp,pairs in (node.get(cls) or {}).items():
            for key,m in pairs.items():
                a,b=comp[cls][grp][key]
                rows.append(dict(pl=pipe,cls=cls,grp=grp,key=key,a=a,b=b,**m))
df=pd.DataFrame(rows)
df['nstep']=df.pl.str.count(r'\+')+1
for c in ('subject','scanner','protocol','run'):
    df['a_'+c]=df.a.map(lambda x: acq[x][c]); df['b_'+c]=df.b.map(lambda x: acq[x][c])
df.to_pickle('pairs.pkl')
