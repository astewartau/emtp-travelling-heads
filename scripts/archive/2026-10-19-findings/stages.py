import json, pandas as pd, numpy as np
from scipy.stats import spearmanr
df=pd.read_pickle('pairs.pkl'); df=df[df.abs_slope_dev<=2]
e=df[df.a_subject!='mgh']
P=e.pivot_table(index='pl',columns='cls',values='abs_slope_dev',aggfunc='median')
P.columns=['IP','IS','TR']
bias=e[e.cls=='inter_scanner'].groupby('pl').ba_bias_ppm.apply(lambda s: s.abs().median()); P['IS_bias']=bias
pil=df[df.a_subject=='mgh'].groupby('pl').abs_slope_dev.median(); P['pilot_all']=pil
sp=P.index.str.split('+')
P['n']=sp.str.len()
P['fm']=np.where(P.n==3, sp.str[0], np.where(P.n==2, sp.str[0], None))
P['bfr']=np.where(P.n==3, sp.str[1], None)
P['dip']=sp.str[-1]
P.to_pickle('pipes.pkl')
three=P[P.n==3]
def eta(col, fac):
    g=three.groupby(fac)[col]; m=three[col].mean()
    return (g.count()*(g.mean()-m)**2).sum()/((three[col]-m)**2).sum()
print('3-step pipelines', len(three))
for col in ('IS','TR','IP'):
    print(col, {f: round(eta(col,f),3) for f in ('fm','bfr','dip')}, 'median', round(three[col].median(),4))
# two-way R2 with all main effects
import itertools
for col in ('IS','TR'):
    X=pd.get_dummies(three[['fm','bfr','dip']],drop_first=True).astype(float); X.insert(0,'c',1.0)
    y=three[col].values; b,*_=np.linalg.lstsq(X.values,y,rcond=None); r2=1-((y-X.values@b)**2).sum()/((y-y.mean())**2).sum()
    print(col,'main-effects R2',round(r2,3))
for fac in ('fm','bfr','dip'):
    print('\n== by',fac); print(three.groupby(fac)[['IS','TR','IP','IS_bias']].median().sort_values('IS').round(4).to_string())
print('\n== 2-step (fm+span) & e2e'); print(P[P.n<3][['IS','TR','IP','IS_bias']].sort_values('IS').round(4).to_string())
print('\n== top 15 pipelines by IS'); print(P.sort_values('IS')[['IS','TR','IP','IS_bias','pilot_all']].head(15).round(4).to_string())
print('\n== worst 10'); print(P.sort_values('IS')[['IS','TR','IP']].tail(10).round(4).to_string())
