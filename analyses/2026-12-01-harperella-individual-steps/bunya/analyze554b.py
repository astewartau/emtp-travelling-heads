#!/usr/bin/env python3
"""#554 scans, QSMxT defaults + HARPERELLA: template tuu 0.5 vs individual + global, on the default
phase-quality mask and against BET-mask references; #554 harmonization subset pairs. Metrics as analyze554.py
(field: share of voxels |d| > 3 Hz after removing the median; chi: RMS ppb / share > 20 ppb). Usage: analyze554b.py ROOT"""
import itertools, json, re, sys
from pathlib import Path
import nibabel as nib, numpy as np
ROOT = Path(sys.argv[1]); OLD = Path("$EMTP_SCRATCH/src/romeo-template")
sys.path.insert(0, str(OLD / "scripts/qsmci"))
import repro_eval
repro_eval.ALIGN = Path("$EMTP_SCRATCH/src/QSM-CI/data/harmonization/_align")
PILOTS = (OLD / "scripts/pilots.txt").read_text().split(); HARM = (OLD / "scripts/harm.txt").read_text().split()
def find(acq, cfg, pat):
    hits = [h for h in sorted((ROOT / "out" / acq / cfg / "derivatives/qsmxt").rglob(pat)) if "workflow" not in h.parts and ("desc-" in pat or "desc-" not in h.name)]
    if len(hits) != 1: raise FileNotFoundError(f"{acq}/{cfg}: {pat}: {hits}")
    return hits[0]
load = lambda p: np.asanyarray(nib.load(str(p)).dataobj, dtype=np.float64)
_c = {}
def run(acq, cfg):
    if (acq, cfg) not in _c:
        field = load(find(acq, cfg, "*desc-total_fieldmap.nii.gz")); fmask = load(find(acq, cfg, "*_mask.nii.gz")) > 0
        chi = load(find(acq, cfg, "*_Chimap.nii.gz")); qmask = load(find(acq, cfg, "*desc-qsm_mask.nii.gz")) > 0
        _c[(acq, cfg)] = {"field": field, "fmask": fmask & np.isfinite(field) & (field != 0), "chi": chi, "qmask": qmask & np.isfinite(chi)}
    return _c[(acq, cfg)]
def field_diff(a, b):
    m = a["fmask"] & b["fmask"]; d = a["field"][m] - b["field"][m]; d -= np.median(d); v = np.abs(d)
    return {"frac_gt3Hz": round(float(np.mean(v > 3)), 4), "p99_Hz": round(float(np.percentile(v, 99)), 2), "n": int(m.sum())}
def chi_diff(a, b):
    m = a["qmask"] & b["qmask"]; v = np.abs(a["chi"][m] - b["chi"][m]) * 1000
    return {"rms_ppb": round(float(np.sqrt(np.mean(v ** 2))), 2), "frac_gt20ppb": round(float(np.mean(v > 20)), 4)}
def cmp(acq, x, y):
    try: a, b = run(acq, x), run(acq, y)
    except FileNotFoundError as e: return {"error": str(e)[:200]}
    return {"field": field_diff(a, b), "chi": chi_diff(a, b)}
out = {"pilots": {}}
for acq in PILOTS:
    r = {f"{x}_vs_{y}": cmp(acq, x, y) for x, y in [("def05", "bet05"), ("defI", "betI"), ("defI", "bet05"), ("def05", "betI"), ("betI", "bet05"), ("defI", "def05")]}
    out["pilots"][acq] = r
    print(acq, json.dumps({k: (v["field"]["frac_gt3Hz"], v["chi"]["rms_ppb"]) if "field" in v else v for k, v in r.items()}))
import SimpleITK as sitk
frames = repro_eval._Frames(sitk); tfm_dir = OLD / "analysis/tfm"; rows = {}
for acq in HARM:
    target, fixed, dseg, roi_masks = frames(acq.split("-")[0]); tfm = sitk.ReadTransform(str(tfm_dir / f"{acq}.tfm"))
    for c in ("def05", "defI"):
        repro_eval.RESULTS = ROOT / "analysis554_recon"; rid = f"{acq}--{c}"
        (repro_eval.RESULTS / rid).mkdir(parents=True, exist_ok=True); link = repro_eval.RESULTS / rid / "recon.nii.gz"
        try: tgt = find(acq, c, "*_Chimap.nii.gz")
        except FileNotFoundError as e: print("missing", e); continue
        if not link.exists(): link.symlink_to(tgt)
        rows[(acq, c)] = repro_eval._roi_row(rid, acq, fixed, dseg, roi_masks, tfm, sitk)
meta = {a: dict(zip(("subject", "scanner", "protocol", "run"), re.fullmatch(r"(s\d+)-(.+)-(bridge|local)-run(\d+)", a).groups())) for a in HARM}
pairs = []
for x, y in itertools.combinations(HARM, 2):
    mx, my = meta[x], meta[y]
    if mx["subject"] != my["subject"] or mx["protocol"] != my["protocol"] or mx["scanner"] == my["scanner"]: continue
    p = {"x": x, "y": y}
    for c in ("def05", "defI"):
        if (x, c) in rows and (y, c) in rows:
            met, rej = repro_eval._pair_metrics(rows[(x, c)]["rois"], rows[(y, c)]["rois"]); p[c] = met or rej
    pairs.append(p)
out["harm"] = {"pairs": pairs, "summary": {}}
for c in ("def05", "defI"):
    d = [p[c]["abs_slope_dev"] for p in pairs if c in p and "abs_slope_dev" in p[c]]
    if d: out["harm"]["summary"][c] = {"mean": round(float(np.mean(d)), 4), "median": round(float(np.median(d)), 4), "n": len(d)}
print("harm", json.dumps(out["harm"]["summary"]))
for p in pairs: print(p["x"], p["y"], {c: round(p[c]["abs_slope_dev"], 3) for c in ("def05", "defI") if c in p and "abs_slope_dev" in p[c]})
(ROOT / "analysis554b.json").write_text(json.dumps(out, indent=1))
