# Pair metrics (campaign comparison plan) for t0 / t05 / indiv: new rows + the 25 Nov pilot rows.
import sys, json, glob, statistics as st
from pathlib import Path
sys.path.insert(0, "$EMTP_SCRATCH/scripts"); import repro_eval as re_
E = Path("$EMTP_SCRATCH/2026-12-01-harperella-indiv"); OLD = Path("$EMTP_SCRATCH/2026-11-25-qsmnet-romeo")
S = {}
for f in glob.glob(str(OLD / "rows-pilot/*.json")) + glob.glob(str(E / "rows/*.json")):
    for r in json.load(open(f)): S.setdefault((r["pipeline"], r["mode"]), {})[r["acq"]] = r["rois"]
acqs = {k: v for k, v in re_.repro_acquisitions().items() if not k.startswith("s0")}
plan = re_.comparison_plan(acqs)
CLS = [("inter_scanner", lambda c, g: c == "inter_scanner"), ("inter_scanner_local", lambda c, g: c == "inter_scanner" and not g.endswith("/bridge")),
       ("test_retest", lambda c, g: c == "test_retest"), ("vs_bridge", lambda c, g: c == "inter_protocol")]
out = {}
for p in sorted({p for p, m in S}):
    modes = [m for m in ("t0", "t05", "indiv") if (p, m) in S]; out[p] = {}
    for cls, sel in CLS:
        vals = {m: [] for m in modes}
        for c, g, k, a, b in plan:
            if not sel(c, g): continue
            r = {}
            for m in modes:
                s = S[(p, m)]
                if a in s and b in s:
                    x = re_._pair_metrics(s[a], s[b])[0]; r[m] = x and x["abs_slope_dev"]
            if len(r) == len(modes) and None not in r.values():
                for m in modes: vals[m].append(r[m])
        if vals[modes[0]]:
            out[p][cls] = {"n": len(vals[modes[0]]), **{m: round(100 * st.median(vals[m]), 1) for m in modes}}
            if "t05" in vals and "indiv" in vals:
                out[p][cls]["pairs_indiv_better_by_gt1pt"] = sum(1 for x, y in zip(vals["t05"], vals["indiv"]) if x - y > 0.01)
                out[p][cls]["pairs_indiv_worse_by_gt1pt"] = sum(1 for x, y in zip(vals["t05"], vals["indiv"]) if y - x > 0.01)
    print(p); [print("   ", c, v) for c, v in out[p].items()]
(E / "metricsA.json").write_text(json.dumps(out, indent=1))
