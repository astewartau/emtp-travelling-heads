"""Table 1: sources of spread in pallidum susceptibility (SD, ppb), all three-step pipelines, by protocol."""
import os, numpy as np, pandas as pd

D = os.environ['EMTP_RESULTS']  # QSM-CI travelling-heads results export (v10)
regions = pd.read_csv(f'{D}/regional_chi_ppb.csv')
summ = pd.read_csv(f'{D}/pipeline_summary.csv')
R = 'Pallidum'
keys = ['pipeline', 'subject', 'scanner', 'protocol']
r = regions[regions.pipeline.isin(set(summ[summ.n_steps == 3].pipeline))]
cond = r.groupby(keys)[R].mean().reset_index()  # mean over runs

out = {}
for lab, prots in [('Bridge', ['bridge']), ('Local', ['local']), ('Both', ['bridge', 'local'])]:
    c, x = cond[cond.protocol.isin(prots)], r[r.protocol.isin(prots)]
    sc = c.groupby(['pipeline', 'subject', 'protocol'])[R].agg(['std', 'count'])
    out[lab] = {
        'Rescan': x.groupby(keys)[R].std().groupby('pipeline').median().median(),
        'Protocol': cond.groupby(['pipeline', 'subject', 'scanner'])[R].std().groupby('pipeline').median().median()
        if lab == 'Both' else np.nan,
        'Scanner': sc[sc['count'] > 1]['std'].groupby('pipeline').median().median(),
        'Pipeline': c.groupby(['subject', 'scanner', 'protocol'])[R].std().median(),
        'Between subjects': c[c.scanner == 'site1-achieva'].groupby(['pipeline', 'protocol'])[R].std()
        .groupby('pipeline').median().median(),
    }
t = pd.DataFrame(out).round(1)
t.to_csv('table1_spread.csv')
print(t, '\npipelines:', r.pipeline.nunique())
