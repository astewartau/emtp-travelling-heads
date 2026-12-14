#!/usr/bin/env python3
"""#6 pipeline-conversion spread for the toolbox sets (6 and 10 members), on the v12.2 regional values in
../repo-v12/data. Runs repo-v12's followup.pipeline_conversion_good unchanged, with emtp.good_pipelines returning the
toolbox sets (top-10 % slot -> toolbox6, top-25 % slot -> toolbox10). Outputs to conversion/."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
REPO12 = HERE.parent / 'repo-v12'
sys.path[:0] = [str(REPO12 / 'analysis'), str(HERE)]
import emtp  # noqa: E402
from analyse_toolbox import TOOLBOX6, TOOLBOX10  # noqa: E402
T6 = list(TOOLBOX6.values()); T10 = T6   # all542: no 10-member set (its 4 extra chains are outside the set)
emtp.good_pipelines = lambda f: T6 if f == emtp.GOOD_PIPELINE_FRACTION else T10
import followup  # noqa: E402
OUT = HERE / 'conversion'; OUT.mkdir(exist_ok=True); followup.OUT = OUT
reg = emtp.regions()
missing = [p for p in T10 if p not in set(reg.pipeline)]
assert not missing, missing
res = followup.pipeline_conversion_good(reg)
res = {{'good_top10': 'toolbox6'}.get(k, k): v for k, v in res.items() if k != 'good_top25'}
(OUT / 'conversion_toolbox.json').write_text(json.dumps(res, indent=1) + '\n')
for s, v in res.items():
    for reg_ in ('Pallidum', 'Caudate'):
        x = v[reg_]
        print(s, v['n_pipelines'], reg_, 'none', x['none']['pipeline_sd_ppb']['median'], 'in', x['in_sample']['pipeline_sd_ppb']['median'],
              'refbridge', x['from_reference_bridge']['pipeline_sd_ppb']['median'], 'scanner', x['scanner_sd_ppb'], 'rescan', x['rescan_sd_ppb'])
