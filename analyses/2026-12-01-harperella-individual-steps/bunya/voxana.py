# Where ROMEO template mode at tuu 0.5 (t05) and individual + global (indiv) disagree, which is
# right, where the voxels are, and what each background-removal method makes of them. Usage: voxana.py W OUTDIR ACQ [keep]
import json, sys
from pathlib import Path
import numpy as np, nibabel as nib
from scipy import ndimage as ndi
W, D, A = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]; keep = len(sys.argv) > 4
TP = 2 * np.pi
ld = lambda p: np.asarray(nib.load(str(p)).dataobj, dtype=np.float64)
params = json.load(open(W / "in/params.json")); TE = np.array(params["TE"]); ne = len(TE)
mimg = nib.load(str(W / "in/mask.nii.gz")); aff = mimg.affine; vs = np.array(mimg.header.get_zooms()[:3], float)
mask = ld(W / "in/mask.nii.gz") > 0.5; valid = ld(W / "p/valid.nii.gz") > 0.5; Rm = mask & valid
mag = ld(W / "in/magnitude.nii.gz")
uw = {"t0": ld(W / "p/uw_template.nii.gz"), "indiv": ld(W / "p/uw_indiv_global.nii.gz"),
      "t05": ld(W / "o/new_template_tuu05.nii.gz"), "t0_new": ld(W / "o/new_template.nii.gz")}
tf = {m: ld(W / f"tf/{m}.nii.gz") for m in ("t0", "t05", "indiv") if (W / f"tf/{m}.nii.gz").exists()}
out = {"acq": A, "TE_ms": (TE * 1000).round(2).tolist(), "n_mask": int(mask.sum()), "n_valid": int(Rm.sum())}
def turns(a, b):
    d = (a - b) / TP; ok = np.isfinite(d) & Rm[..., None]
    return np.where(ok, np.rint(d), 0).astype(int), float(np.nanmax(np.abs(np.where(ok, d - np.rint(d), 0))))
pct = lambda x, sel: float(np.median((np.argsort(np.argsort(x[Rm])) / Rm.sum())[sel[Rm]] * 100)) if sel[Rm].any() else None
# sanity: tuu_check's t0 == probe's t0 (v12.2 qsm-core vs the #492 build at tuu 0); probe/tuu_check B0 == production field
k, r = turns(uw["t0_new"], uw["t0"]); out["sanity_t0_new_vs_probe_turn_voxels"] = int((k != 0).any(-1).sum())
for nm, f, m in (("t0", W / "p/b0_template.nii.gz", "t0"), ("indiv", W / "p/b0_indiv_global.nii.gz", "indiv"), ("t05", W / "b0_t05.nii.gz", "t05")):
    if f.exists() and m in tf:
        d = np.abs(ld(f) - tf[m])[Rm]; out[f"sanity_b0_{nm}_vs_production"] = {"max_ppm": float(d.max()), "n_gt_1e-4ppm": int((d > 1e-4).sum())}
# 1. turn differences per echo
DV = {}
for a, b in (("t05", "indiv"), ("t0", "indiv"), ("t0", "t05")):
    K, res = turns(uw[a], uw[b]); Dm = (K != 0).any(-1); DV[(a, b)] = (K, Dm)
    first = np.where(Dm, np.argmax(K != 0, -1) + 1, 0)
    last = K[..., -1][Dm]
    out[f"{a}_vs_{b}"] = {"n": int(Dm.sum()), "pct_mask": round(100 * Dm.sum() / Rm.sum(), 3), "max_nonint_residual": round(res, 6),
        "per_echo": [int((K[..., e] != 0)[Rm].sum()) for e in range(ne)],
        "first_echo_hist": [int((first == e + 1).sum()) for e in range(ne)],
        "last_echo_abs_turns_hist": {str(t): int((np.abs(last) == t).sum()) for t in range(0, 4)} | {">=4": int((np.abs(last) >= 4).sum())}}
K05, D05 = DV[("t05", "indiv")]; K0, D0 = DV[("t0", "indiv")]
out["overlap"] = {"t05_errors_also_t0_errors_pct": round(100 * (D05 & D0).sum() / max(D05.sum(), 1), 1),
                  "t0_errors_fixed_by_t05_pct": round(100 * (D0 & ~D05).sum() / max(D0.sum(), 1), 1),
                  "new_in_t05_not_t0": int((D05 & ~D0).sum())}
# 2. who is right at D05: temporal linearity (LS line through the origin, MCPC-corrected phase) and spatial roughness
def lin_res(u):  # per-voxel RMS residual of phase vs TE through origin, magnitude-weighted
    w = np.nan_to_num(mag); a = (w * u * TE).sum(-1) / np.maximum((w * TE ** 2).sum(-1), 1e-12)
    return np.sqrt((w * (u - a[..., None] * TE) ** 2).sum(-1) / np.maximum(w.sum(-1), 1e-12))
lr = {m: lin_res(np.nan_to_num(uw[m])) for m in ("t05", "indiv")}
sel = D05 & Rm
out["who_is_right_at_D05"] = {"temporal_linear_fit_better": {"t05": int((lr["t05"] < lr["indiv"])[sel].sum()), "indiv": int((lr["indiv"] < lr["t05"])[sel].sum())},
    "median_lin_residual_rad": {m: round(float(np.median(lr[m][sel])), 3) if sel.any() else None for m in lr}}
rough = {}
for m in ("t05", "indiv"):
    e = ne - 1; v = np.where(Rm, np.nan_to_num(uw[m][..., e]), 0); med = ndi.median_filter(v, size=3)
    rough[m] = np.abs(v - med) > 1.0
out["who_is_right_at_D05"]["last_echo_rough_gt1rad"] = {m: int((rough[m] & sel & (K05[..., -1] != 0)).sum()) for m in rough}
# individual mode's own whole-region offsets: indiv's per-echo turn vs its own temporal prediction (echo e vs e-1 * TE ratio)
def temporal_breaks(u):
    c = []
    for e in range(1, ne):
        p = u[..., e - 1] * TE[e] / TE[e - 1]; c.append(int((np.abs(np.rint((np.nan_to_num(u[..., e]) - np.nan_to_num(p)) / TP)) > 0)[Rm].sum()))
    return c
out["temporal_breaks_per_echo"] = {m: temporal_breaks(uw[m]) for m in ("t05", "indiv")}
# 3. where: edge distance, magnitude, ROMEO quality, field gradient, clusters, veins
edt = ndi.distance_transform_edt(mask, sampling=vs)
qf = W / "quality.nii.gz"; q = ld(qf) if qf.exists() else None
gb = np.linalg.norm(np.stack(np.gradient(np.nan_to_num(tf.get("indiv", np.zeros(mask.shape))), *vs)), axis=0)
def where(Dm):
    s = Dm & Rm
    if not s.any(): return {"n": 0}
    lab, n = ndi.label(s, structure=np.ones((3, 3, 3))); sz = np.bincount(lab.ravel())[1:]
    er1 = ndi.binary_erosion(mask, iterations=1); er3 = ndi.binary_erosion(mask, iterations=3)
    return {"n": int(s.sum()), "within_3mm_edge_pct": round(100 * float((edt[s] <= 3).mean()), 1), "brain_within_3mm_pct": round(100 * float((edt[Rm] <= 3).mean()), 1),
            "median_edge_mm": round(float(np.median(edt[s])), 1), "brain_median_edge_mm": round(float(np.median(edt[Rm])), 1),
            "removed_by_erode1_pct": round(100 * float((~er1[s]).mean()), 1), "removed_by_erode3_pct": round(100 * float((~er3[s]).mean()), 1),
            "last_echo_mag_pct_rank": pct(mag[..., -1], s), "echo1_mag_pct_rank": pct(mag[..., 0], s),
            "romeo_quality_pct_rank": pct(q, s) if q is not None else None,
            "romeo_quality_median": round(float(np.median(q[s])), 3) if q is not None else None, "romeo_quality_brain_median": round(float(np.median(q[Rm])), 3) if q is not None else None,
            "gradB0_pct_rank": pct(gb, s), "clusters": int(n), "largest": int(sz.max()), "share_in_ge100": round(float(sz[sz >= 100].sum() / sz.sum()), 2),
            "share_in_le5": round(float(sz[sz <= 5].sum() / sz.sum()), 2)}
out["where_D05"] = where(D05); out["where_D0"] = where(D0)
# 4. total and local fields: t05 - indiv (and t0 - indiv)
def fdiff(a, b, m):
    d = (a - b)[m]; d = d - np.median(d); v = np.abs(d); return v, d
tfd = {}
for x in ("t0", "t05"):
    if x in tf and "indiv" in tf:
        m = Rm & (tf[x] != 0) & (tf["indiv"] != 0); v, _ = fdiff(tf[x], tf["indiv"], m)
        big = np.zeros(mask.shape, bool); big[m] = v > 0.01
        tfd[x] = big
        out[f"totalfield_{x}_vs_indiv"] = {"gt_0.01ppm": int(big.sum()), "pct": round(100 * float((v > 0.01).mean()), 3), "in_D_pct": round(100 * float(DV[(x, 'indiv')][1][big].mean()), 1) if big.any() else None}
far05 = ndi.distance_transform_edt(~D05, sampling=vs) if D05.any() else np.full(mask.shape, 1e9)
out["localfield"] = {}
for b in ("vsharp-qsmrs", "harperella-qsmrs", "harperella-qsmrs.sti", "harperella-qsmrs.erode3", "iharperella-qsmrs.wholerim"):
    fs = {m: W / f"lf/{m}_{b}.nii.gz" for m in ("t0", "t05", "indiv")}
    if not (fs["t05"].exists() and fs["indiv"].exists()): continue
    L = {m: ld(f) for m, f in fs.items() if f.exists()}
    lm = (L["t05"] != 0) & (L["indiv"] != 0) & Rm
    r = {"mask_vox": int(lm.sum()), "mask_pct_of_brain": round(100 * float(lm.sum() / Rm.sum()), 1),
         "D05_inside_mask_pct": round(100 * float(lm[D05].mean()), 1) if D05.any() else None}
    for x in ("t0", "t05"):
        if x not in L: continue
        m = lm & (L[x] != 0); v, d = fdiff(L[x], L["indiv"], m)
        r[x] = {"gt_0.01ppm_pct": round(100 * float((v > 0.01).mean()), 3), "gt_0.01ppm": int((v > 0.01).sum()), "rms_ppb": round(1000 * float(np.sqrt(np.mean(d ** 2))), 2),
                "p99_ppb": round(1000 * float(np.percentile(v, 99)), 2), "max_ppm": round(float(v.max()), 3)}
        if x == "t05":
            big = np.zeros(mask.shape, bool); big[m] = v > 0.01
            r[x]["gt_0.01ppm_farther_than_5mm_from_D05_pct"] = round(100 * float((far05[big] > 5).mean()), 1) if big.any() else None
            r[x]["gt_0.01ppm_within_3mm_edge_pct"] = round(100 * float((edt[big] <= 3).mean()), 1) if big.any() else None
            if keep and b in ("vsharp-qsmrs", "harperella-qsmrs", "harperella-qsmrs.sti"):
                dd = np.zeros(mask.shape, np.float32); dd[m] = d; (D / "maps" / A).mkdir(parents=True, exist_ok=True)
                nib.save(nib.Nifti1Image(dd, aff), str(D / "maps" / A / f"lf_t05_minus_indiv_{b}.nii.gz"))
    out["localfield"][b] = r
if keep:
    (D / "maps" / A).mkdir(parents=True, exist_ok=True)
    nib.save(nib.Nifti1Image(np.where(D05, np.argmax(K05 != 0, -1) + 1, 0).astype(np.int8), aff), str(D / "maps" / A / "D05_first_echo.nii.gz"))
    nib.save(nib.Nifti1Image(K05[..., -1].astype(np.int8), aff), str(D / "maps" / A / "K05_last_echo_turns.nii.gz"))
(D / "vox" / f"{A}.json").write_text(json.dumps(out, indent=1)); print(json.dumps({k: out[k] for k in ("t05_vs_indiv", "who_is_right_at_D05")}))
