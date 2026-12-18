import pandas as pd
from pathlib import Path
setl = set(l.strip() for l in open(Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/final/final_set.txt') if l.strip()) | {'romeo-qsmrs+vsharp-qsmrs+heidi-qsmrs.parity'}
r = pd.read_csv(Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/repo-v12/data/regional_chi.csv.gz', usecols=['pipeline','acquisition'])
r = r[r.pipeline.isin(setl)].drop_duplicates(); print('maps', len(r))
p = pd.read_csv(Path(os.environ['EMTP_WORK']) / '2026-10-27-v12/meeting-figs/repo-v12/data/pipelines.csv'); p = p[p.pipeline.isin(setl)]
print('fm', p.field_mapping.nunique(), 'bfr', p.background_removal.nunique(), 'di', p.dipole_inversion.nunique(), 'n_steps', p.n_steps.value_counts().to_dict())
print(p[p.n_steps<3].pipeline.str.split('+').str[-1].nunique())
print(p.field_mapping.value_counts(dropna=False).to_dict()); print(p.background_removal.value_counts(dropna=False).to_dict())
