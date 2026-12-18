import numpy as np, pandas as pd
from pathlib import Path
R = Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/repo-v12/data'
setl = set(l.strip() for l in open(Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/final/final_set.txt') if l.strip()) | {'romeo-qsmrs+vsharp-qsmrs+heidi-qsmrs.parity'}
sc = pd.read_csv(Path.home()/'code/emtp-travelling-heads/data/pipelines.csv').set_index('pipeline').challenge2_xsim_full_pipeline
sc = sc[sc.index.isin(setl)].dropna()
g10 = set(sc.index[sc >= sc.quantile(.9)]); g25 = set(sc.index[sc >= sc.quantile(.75)]); print('top10', len(g10), 'top25', len(g25))
reg = pd.read_csv(R/'regional_chi.csv.gz', usecols=['pipeline','acquisition','region','n_voxels','mean_ppm'])
reg = reg[reg.pipeline.isin(setl)]
acq = pd.read_csv(R/'acquisitions.csv').set_index('acquisition')
reg = reg[~reg.acquisition.isin(acq.index[(acq.scanner=='site1-achieva')&(acq.protocol=='bridge')])]
for region in ('Pallidum','Caudate'):
    r = reg[reg.region.isin([f'Left-{region}', f'Right-{region}'])]
    w = r.assign(s=r.n_voxels*r.mean_ppm).groupby(['pipeline','acquisition'])[['s','n_voxels']].sum()
    b = (1000*w.s/w.n_voxels).rename('v').reset_index().join(acq, on='acquisition')
    for name, S in (('good', g10), ('all', setl)):
        cond = b[b.pipeline.isin(S)].groupby(['pipeline','subject','scanner','protocol']).v.mean()
        print(region, name, 'none pipeline SD median', round(cond.groupby(['subject','scanner','protocol']).std().median(),2))
