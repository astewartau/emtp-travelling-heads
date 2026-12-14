import nbformat as nbf
p='export/qsmci_travelling_heads_results/analysis.ipynb'
nb=nbf.read(p,as_version=4)
nb.cells.append(nbf.v4.new_markdown_cell("## Sources of spread in deep grey matter (SD of χ, ppb)"))
nb.cells.append(nbf.v4.new_code_cell('''REGIONS = ["Pallidum", "Putamen", "Caudate", "Thalamus"]
best25 = set(three[three.inter_scanner_all_median_abs_slope_dev
                   <= three.inter_scanner_all_median_abs_slope_dev.quantile(.25)].pipeline)
r = regions[regions.pipeline.isin(set(three.pipeline))]
keys = ["pipeline", "subject", "scanner", "protocol"]
cond = r.groupby(keys)[REGIONS].mean().reset_index()            # mean over runs

def spread(cond, runs):
    rescan = runs.groupby(keys)[REGIONS].std().groupby("pipeline").median().median()
    sc = cond.groupby(["pipeline", "subject", "protocol"])[REGIONS].agg(["std", "count"])
    scanner = pd.DataFrame({k: sc[(k, "std")][sc[(k, "count")] > 1] for k in REGIONS}).groupby("pipeline").median().median()
    pipeline = cond.groupby(["subject", "scanner", "protocol"])[REGIONS].std().median()
    site1 = cond[(cond.scanner == "site1-achieva") & (cond.protocol == "bridge")]
    subjects = site1.groupby("pipeline")[REGIONS].std().median()
    return rescan, scanner, pipeline, subjects

rescan, scanner, pipeline_all, subjects = spread(cond, r)
pipeline_best = spread(cond[cond.pipeline.isin(best25)], r[r.pipeline.isin(best25)])[2]
pd.DataFrame({
    "rescan (same scanner and pipeline)": rescan,
    "different scanner (same pipeline)": scanner,
    "different pipeline, best 25% by inter-scanner |a-1|": pipeline_best,
    "different pipeline, all three-step": pipeline_all,
    "different people (site1 Achieva, bridge)": subjects,
}).T'''))
nbf.write(nb,p)
