import nbformat as nbf
nb = nbf.v4.new_notebook(); C = []
md = lambda s: C.append(nbf.v4.new_markdown_cell(s))
code = lambda s: C.append(nbf.v4.new_code_cell(s))
md("# QSM-CI travelling-head harmonization: analysis")
code('''import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

fits = pd.read_csv("pair_fits.csv")
summary = pd.read_csv("pipeline_summary.csv")
acq = pd.read_csv("acquisitions.csv")
regions = pd.read_csv("regional_chi_ppb.csv")
pd.set_option("display.precision", 2)

def per_pipeline(f, comparison, protocol=None, value="abs_slope_dev"):
    """Median of `value` over each pipeline's pairs."""
    f = f[f.comparison == comparison]
    if protocol is not None:
        f = f[f.protocol_x == protocol]
    return f.groupby("pipeline")[value].median()

three = summary[summary.n_steps == 3].copy()
three[["fm", "bfr", "dip"]] = three.pipeline.str.split("+", expand=True)
scored = three[three.challenge2_xsim_full_pipeline.notna()].copy()
scored["xsim_ge_025"] = scored.challenge2_xsim_full_pipeline >= 0.25
scored["top10"] = scored.challenge2_xsim_full_pipeline >= scored.challenge2_xsim_full_pipeline.quantile(0.9)
len(fits), len(summary), len(scored)''')
md("## Headline tables")
md("### By comparison type (|a−1|, %, per-pipeline medians)")
code('''rows = []
for comp in ["test_retest", "inter_protocol", "inter_scanner"]:
    v = per_pipeline(fits, comp) * 100
    f = fits[fits.comparison == comp]
    rows.append(dict(comparison=comp, median=v.median(), q25=v.quantile(.25), q75=v.quantile(.75),
                     p10=v.quantile(.10), median_pearson_r=f.pearson_r.median(), pairs=len(f)))
pd.DataFrame(rows)''')
md("### By protocol (|a−1|, %)")
code('''best = (summary.inter_scanner_all_median_abs_slope_dev
        <= summary[summary.n_steps == 3].inter_scanner_all_median_abs_slope_dev.quantile(.25)) & (summary.n_steps == 3)
rows = []
for p in ["bridge", "local"]:
    v = summary[f"inter_scanner_{p}_median_abs_slope_dev"] * 100
    tr = summary[f"test_retest_{p}_median_abs_slope_dev"] * 100
    rows.append(dict(protocol=p, inter_scanner_median=v.median(), inter_scanner_mean=v.mean(),
                     inter_scanner_p5=v.quantile(.05), inter_scanner_p95=v.quantile(.95),
                     inter_scanner_median_best25=v[best].median(), test_retest_median=tr.median()))
pd.DataFrame(rows)''')
md("### Local vs bridge on the same scanner (|a−1|, %)")
code('''f = fits[fits.comparison == "inter_protocol"]
(f.groupby(["scanner_x", "pipeline"]).abs_slope_dev.median().groupby("scanner_x").median() * 100).sort_values().to_frame("median")''')
md("### By scanner pair (inter-scanner |a−1|, %; bias in ppb)")
code('''f = fits[fits.comparison == "inter_scanner"].assign(scanner_pair=lambda d: d.scanner_x + " - " + d.scanner_y)
sp = f.groupby(["scanner_pair", "protocol_x", "pipeline"]).abs_slope_dev.median().groupby(["scanner_pair", "protocol_x"]).median().unstack() * 100
bias = f.groupby(["scanner_pair", "pipeline"]).ba_bias_ppm.median().groupby("scanner_pair").median() * 1000
sp.join(bias.rename("median_bias_ppb"))''')
md("### Test–retest by scanner (|a−1|, %)")
code('''f = fits[fits.comparison == "test_retest"]
f.groupby(["scanner_x", "protocol_x", "pipeline"]).abs_slope_dev.median().groupby(["scanner_x", "protocol_x"]).median().unstack() * 100''')
md("### Variance explained by each step (eta squared, three-step pipelines)")
code('''rows = []
for col, name in [("inter_scanner_all_median_abs_slope_dev", "inter_scanner"),
                  ("test_retest_all_median_abs_slope_dev", "test_retest"),
                  ("inter_protocol_median_abs_slope_dev", "inter_protocol")]:
    y = three[col]; m = y.mean(); tot = ((y - m) ** 2).sum()
    for fac in ["bfr", "dip", "fm"]:
        g = three.groupby(fac)[col]
        rows.append(dict(measure=name, step=fac, eta_squared=(g.count() * (g.mean() - m) ** 2).sum() / tot))
pd.DataFrame(rows).pivot(index="step", columns="measure", values="eta_squared")''')
md("## Protocol reproducibility (as on the QSM-CI results page)")
code('''METRICS = {
    "Inter-scanner |a−1| (%)": ("inter_scanner", "abs_slope_dev", 100),
    "Test–retest |a−1| (%)": ("test_retest", "abs_slope_dev", 100),
    "Local vs bridge |a−1| (%)": ("inter_protocol", "abs_slope_dev", 100),
    "Inter-scanner Bland–Altman bias (ppb)": ("inter_scanner", "ba_bias_ppm", 1000),
}
rows = []
fig, axs = plt.subplots(len(METRICS), 1, figsize=(10, 11))
for ax, (label, (comp, value, scale)) in zip(axs, METRICS.items()):
    protos = ["local"] if comp == "inter_protocol" else ["bridge", "local"]
    data = {p: (per_pipeline(fits, comp, None if comp == "inter_protocol" else p, value) * scale).dropna() for p in protos}
    rng = np.random.default_rng(0)
    for i, (p, v) in enumerate(data.items()):
        y = len(data) - 1 - i
        q5, q25, q50, q75, q95 = np.percentile(v, [5, 25, 50, 75, 95])
        ax.scatter(v, y + rng.uniform(-.25, .25, len(v)), s=4, alpha=.4, color="#4C78A8", lw=0)
        ax.add_patch(plt.Rectangle((q25, y - .2), q75 - q25, .4, fill=False, ec="#1F4E79", lw=1.5))
        ax.plot([q50, q50], [y - .2, y + .2], color="#1F4E79", lw=2.5)
        ax.plot([q5, q25], [y, y], color="#555", lw=1); ax.plot([q75, q95], [y, y], color="#555", lw=1)
        ax.plot(v.mean(), y, "D", color="#F2A900", ms=8, mec="white")
        rows.append(dict(metric=label, protocol=p, pipelines=len(v), median=q50, mean=v.mean(), p5=q5, p95=q95))
    ax.set_yticks(range(len(data))); ax.set_yticklabels(list(reversed(list(data))))
    ax.set_xlabel(label)
    if value == "abs_slope_dev":
        ax.set_xlim(0, np.percentile(np.concatenate([v.values for v in data.values()]), 97))
fig.tight_layout(); plt.show()
pd.DataFrame(rows)''')
md("## Scan–rescan vs inter-scanner, by QSM Challenge 2.0 xSIM")
code('''groups = {"all": scored.index == scored.index, "xSIM >= 0.25": scored.xsim_ge_025, "top 10% xSIM": scored.top10}
fig, axs = plt.subplots(1, 2, figsize=(13, 6), sharex=True, sharey=True)
rows = []
for ax, p in zip(axs, ["bridge", "local"]):
    x = scored[f"test_retest_{p}_median_abs_slope_dev"] * 100
    y = scored[f"inter_scanner_{p}_median_abs_slope_dev"] * 100
    good, top = scored.xsim_ge_025, scored.top10
    ax.scatter(x[~good], y[~good], s=10, c="#BBBBBB", lw=0, label="xSIM < 0.25")
    ax.scatter(x[good & ~top], y[good & ~top], s=14, c="#7FA6CC", lw=0, label="xSIM >= 0.25")
    ax.scatter(x[top], y[top], s=26, c="#2F5D8A", lw=0, label="top 10% xSIM")
    ax.plot([0.5, 10], [0.5, 10], "--", c="#999", lw=1)
    for name, sel in groups.items():
        rows.append(dict(protocol=p, group=name, pipelines=int(sel.sum()), test_retest_median=x[sel].median(),
                         inter_scanner_median=y[sel].median()))
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title(p); ax.set_xlabel("Scan–rescan |a−1| (%)")
axs[0].set_ylabel("Inter-scanner |a−1| (%)"); axs[1].legend(loc="lower right", frameon=False)
fig.tight_layout(); plt.show()
pd.DataFrame(rows)''')
md("## Pipelines selected on the bridge, tested on the local protocols")
code('''b = scored.inter_scanner_bridge_median_abs_slope_dev
l = scored.inter_scanner_local_median_abs_slope_dev
bt = scored.test_retest_bridge_median_abs_slope_dev
best_bridge = b <= b.quantile(0.25)
sel = {"all": b == b,
       "best 25% on bridge inter-scanner": best_bridge,
       "best half on bridge rescan and inter-scanner": (b <= b.quantile(.5)) & (bt <= bt.quantile(.5)),
       "Challenge 2.0 top 10%": scored.top10,
       "best 25% on bridge and Challenge 2.0 top 10%": best_bridge & scored.top10}
table = pd.DataFrame([dict(selection=k, pipelines=int(m.sum()), local_inter_scanner_median=100 * l[m].median(),
                           local_inter_scanner_p90=100 * l[m].quantile(.9), bridge_inter_scanner_median=100 * b[m].median())
                      for k, m in sel.items()])
print("Spearman rho, bridge vs local inter-scanner: %.2f" % spearmanr(b, l)[0])

top = scored.top10
fig, ax = plt.subplots(figsize=(8, 7))
ax.axvspan(1, 100 * b[best_bridge].max(), color="#E8EEF5", zorder=0)
rest = ~best_bridge & ~top
ax.scatter(100 * b[rest], 100 * l[rest], s=10, c="#BBBBBB", lw=0, label="other")
ax.scatter(100 * b[best_bridge & ~top], 100 * l[best_bridge & ~top], s=16, c="#7FA6CC", lw=0, label="best 25% on bridge")
ax.scatter(100 * b[top & ~best_bridge], 100 * l[top & ~best_bridge], s=24, facecolors="none", edgecolors="#2F5D8A", label="Challenge 2.0 top 10%")
ax.scatter(100 * b[top & best_bridge], 100 * l[top & best_bridge], s=28, c="#2F5D8A", lw=0, label="both")
ax.plot([1, 80], [1, 80], "--", c="#999", lw=1)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1.5, 80); ax.set_ylim(1.5, 80)
ax.set_xlabel("Bridge: inter-scanner |a−1| (%)"); ax.set_ylabel("Local: inter-scanner |a−1| (%)")
ax.legend(loc="upper left", frameon=False); fig.tight_layout(); plt.show()
table''')
nb.cells = C
nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
nbf.write(nb, "export/qsmci_travelling_heads_results/analysis.ipynb")
