"""#11: do the main conclusions hold within the QC pipeline subset? (reuses emtp.py definitions)"""
import sys, json
from pathlib import Path
import pandas as pd
REPO = Path.home() / 'code/emtp-travelling-heads'
sys.path.insert(0, str(REPO / 'analysis')); import emtp
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
qc = json.loads((Path(__file__).parent / 'qc_pipelines.json').read_text())['qc6']
p = emtp.pipelines().set_index('pipeline')
x = p.challenge2_xsim_full_pipeline
top10 = emtp.good_pipelines()
info = pd.DataFrame({'xsim': x.reindex(qc), 'xsim_rank_of_537': x.rank(ascending=False).reindex(qc),
                     'in_top10': [q in top10 for q in qc]})
fits = pd.read_csv(REPO / 'results/pair_fits.csv.gz', low_memory=False); fits['excluded'] = fits.excluded.fillna('')
pp = emtp.per_pipeline(fits) * 100
cols = [('test_retest', 'bridge'), ('test_retest', 'local'), ('inter_scanner', 'bridge'), ('inter_scanner', 'local'), ('inter_protocol', 'local_vs_bridge')]
per = pp.reindex(qc)[cols]; per.columns = ['tr_bridge', 'tr_local', 'is_bridge', 'is_local', 'local_vs_bridge']
# #14 matched pairs per pipeline (different locals and all pairs)
ok = fits[(fits.excluded == '') & (fits.comparison == 'inter_scanner')]
key = ['pipeline', 'subject_x', 'scanner_x', 'scanner_y', 'run_x', 'run_y']
def matched(d):
    m = d.pivot_table(index=key, columns='protocol', values='abs_slope_dev').dropna()
    return 100 * m.groupby('pipeline').median()
diff = ok[ok.scanner_x.isin(emtp.DIFFERENT_LOCALS) | ok.scanner_y.isin(emtp.DIFFERENT_LOCALS)]
md = matched(diff).reindex(qc); per['diff_bridge'], per['diff_local'] = md.bridge, md.local
md2 = matched(diff[diff.subject_x != 's002001']).reindex(qc); per['diff_noS2_bridge'], per['diff_noS2_local'] = md2.bridge, md2.local
ma = matched(ok).reindex(qc); per['allpairs_bridge'], per['allpairs_local'] = ma.bridge, ma.local
tab = info.join(per)
summary = {}
for name, pipes in [('qc6', qc), ('top10', top10), ('all', list(pp.index))]:
    t = pp.reindex(pipes)[cols]
    mdd, mdn, maa = matched(diff).reindex(pipes), matched(diff[diff.subject_x != 's002001']).reindex(pipes), matched(ok).reindex(pipes)
    summary[name] = {'n': len(pipes), 'tr_bridge': t.iloc[:, 0].median(), 'tr_local': t.iloc[:, 1].median(),
                     'is_bridge': t.iloc[:, 2].median(), 'is_local': t.iloc[:, 3].median(),
                     'allpairs_matched_bridge': maa.bridge.median(), 'allpairs_matched_local': maa.local.median(),
                     'allpairs_share_bridge_lower': (maa.bridge < maa.local).mean(),
                     'diff_bridge': mdd.bridge.median(), 'diff_local': mdd.local.median(), 'diff_share_bridge_lower': (mdd.bridge < mdd.local).mean(),
                     'diff_noS2_bridge': mdn.bridge.median(), 'diff_noS2_local': mdn.local.median(), 'diff_noS2_share_bridge_lower': (mdn.bridge < mdn.local).mean()}
summ = pd.DataFrame(summary).T
# sources of variability (Fig 4), both protocols
reg = emtp.regions()
sp = {}
for name, pipes in [('qc6', qc), ('top10', top10), ('all', None)]:
    r = reg if pipes is None else reg[reg.pipeline.isin(pipes)]
    for region in ['Caudate', 'Pallidum']:
        sp[(name, region)] = emtp.spread(r, region)['both']
spread = pd.DataFrame(sp).T
pd.set_option('display.width', 250)
print(tab.round(2).to_string()); print(summ.round(2).to_string()); print(spread.round(1).to_string())
tab.to_csv(OUT / 'qc_pipelines_metrics.csv', float_format='%.4g')
summ.to_csv(OUT / 'qc_subset_summary.csv', float_format='%.4g')
spread.to_csv(OUT / 'qc_subset_sources_of_variability_ppb.csv', float_format='%.4g')
