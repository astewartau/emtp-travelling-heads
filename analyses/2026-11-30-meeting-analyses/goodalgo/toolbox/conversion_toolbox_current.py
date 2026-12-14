#!/usr/bin/env python3
"""EMTP meeting 30 Nov 2026. Toolbox set (6 pipelines) for the #6 conversion, on exactly the code path and
data of ../conversion_v11set.py (repo-v12 followup.pipeline_conversion_good, v12.2 regional values, emtp.pipelines =
repo-v12/data/pipelines.csv). Run 1 is unpatched (good_top10, good_top25, all) and must reproduce
../conversion-v11set/followup.json; run 2 puts the toolbox set in the top-10 % slot. Output in conversion-current/:
followup.json with good_top10, good_top25, all and toolbox6 plus the merged sd / per-pipeline tables."""
import json, sys
from pathlib import Path
import pandas as pd
HERE = Path(__file__).resolve().parent
G = HERE.parent
sys.path[:0] = [str(G / 'repo-v12/analysis'), str(HERE)]
import emtp  # noqa: E402
emtp.pipelines = lambda: pd.read_csv(G / 'repo-v12/data/pipelines.csv')
import followup  # noqa: E402
from analyse_toolbox import TOOLBOX6  # noqa: E402
OUT = HERE / 'conversion-current'; OUT.mkdir(exist_ok=True)
reg = emtp.regions()
T6 = list(TOOLBOX6.values())
assert all(p in set(reg.pipeline) for p in T6)

tmp1 = OUT / 'run_standard'; tmp1.mkdir(exist_ok=True); followup.OUT = tmp1
res = followup.pipeline_conversion_good(reg)
ref = json.loads((G / 'conversion-v11set/followup.json').read_text())['issue_6_pipeline_conversion_good']
assert json.loads(json.dumps(res)) == ref, 'standard run does not reproduce conversion-v11set'
print('standard run reproduces conversion-v11set/followup.json exactly')

orig = emtp.good_pipelines
emtp.good_pipelines = lambda f=emtp.GOOD_PIPELINE_FRACTION: T6 if f == emtp.GOOD_PIPELINE_FRACTION else orig(f)
tmp2 = OUT / 'run_toolbox'; tmp2.mkdir(exist_ok=True); followup.OUT = tmp2
rt = followup.pipeline_conversion_good(reg)
emtp.good_pipelines = orig
res['toolbox6'] = rt['good_top10']
(OUT / 'followup.json').write_text(json.dumps({'issue_6_pipeline_conversion_good': res}, indent=2) + '\n')
sd = pd.read_csv(tmp2 / 'pipeline_conversion_good_sd.csv'); sd = sd[sd.pipelines == 'good_top10'].assign(pipelines='toolbox6')
pd.concat([pd.read_csv(tmp1 / 'pipeline_conversion_good_sd.csv'), sd]).to_csv(OUT / 'pipeline_conversion_good_sd.csv', index=False, float_format='%.6g')
pp = pd.read_csv(tmp2 / 'pipeline_conversion_good_per_pipeline.csv.gz'); pp = pp[pp.pipelines == 'good_top10'].assign(pipelines='toolbox6')
pd.concat([pd.read_csv(tmp1 / 'pipeline_conversion_good_per_pipeline.csv.gz'), pp]).to_csv(
    OUT / 'pipeline_conversion_good_per_pipeline.csv.gz', index=False, float_format='%.6g', compression={'method': 'gzip', 'mtime': 0})
for s, v in res.items():
    for rg in ('Pallidum', 'Caudate'):
        x = v[rg]
        print(s, v['n_pipelines'], rg, 'none', x['none']['pipeline_sd_ppb']['median'], 'in', x['in_sample']['pipeline_sd_ppb']['median'],
              'refbridge', x['from_reference_bridge']['pipeline_sd_ppb']['median'], 'scanner', x['scanner_sd_ppb'], 'rescan', x['rescan_sd_ppb'],
              '| rms', x['none']['rms_from_consensus_ppb']['median'], x['in_sample']['rms_from_consensus_ppb']['median'], x['from_reference_bridge']['rms_from_consensus_ppb']['median'])
