#!/usr/bin/env python3
"""EMTP meeting 30 Nov 2026, #6 conversion on good pipelines with the good set chosen on the v11
simulation scores (decision 240(1)), on the v12.2 regional values in repo-v12/data. Runs repo-v12's
followup.pipeline_conversion_good and fig_pipeline_conversion_good unchanged, with emtp.pipelines() reading the
v11 pipelines.csv (~/code/emtp-travelling-heads/data/pipelines.csv) and outputs redirected to conversion-v11set/.
The v12.2-score version stays in repo-v12/results/followup (sensitivity)."""
import json, sys
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO12 = HERE / 'repo-v12'
V11_PIPELINES = HERE / 'repo-v12/data/pipelines.csv'   # all542: v11 scores, restricted to set.txt
OUT = HERE / 'conversion-v11set'
sys.path[:0] = [str(REPO12 / 'analysis'), str(REPO12 / 'figures/src')]
import emtp  # noqa: E402
emtp.pipelines = lambda: pd.read_csv(V11_PIPELINES)
import followup  # noqa: E402
followup.OUT = OUT
OUT.mkdir(exist_ok=True)
res = followup.pipeline_conversion_good(emtp.regions())
(OUT / 'followup.json').write_text(json.dumps({'issue_6_pipeline_conversion_good': res}, indent=2) + '\n')
print(json.dumps(res, indent=2))
import followup_plots  # noqa: E402
import fig_pipeline_conversion_good as F  # noqa: E402
F.RES = OUT
followup_plots.OUT = OUT
fig = F.make()
for t in fig.texts:
    t.set_text(t.get_text().replace('top fraction by simulation XSIM.', 'top fraction by simulation XSIM on the v11 scores.'))
F.save(fig, 'pipeline_conversion_good')
