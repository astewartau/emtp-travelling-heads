#!/usr/bin/env python3
"""Score signal-erode vs plain-erosion variants on a COMMON region per pair.
For each pair (scan, ref) and each FM x BFR: resample every variant's chi map into the subject's
target frame (campaign transforms), intersect every variant's valid support in BOTH acquisitions
(and the SynthSeg brain), then per-ROI means (ref-subtracted by the common-region whole-brain mean)
and the orthogonal slope a. Also the campaign-style own-region fit, and native-space rim metrics."""
import json, sys, itertools
from pathlib import Path
import numpy as np, nibabel as nib, SimpleITK as sitk
from scipy import ndimage as ndi
W = Path('$EMTP_SCRATCH/signal-erode-emtp'); NG = Path('$EMTP_SCRATCH/qsmci-repro-ng')
ALIGN = NG / 'data/harmonization/_align'
V = [l.split()[0] for l in (W/'scripts/variants.txt').read_text().splitlines() if l.strip()]
PAIRS = [l.split() for l in (W/'scripts/pairs.txt').read_text().splitlines() if l.strip()]
ROI = [2,3,7,8,10,11,12,13,16,17,18,26,28,41,42,46,47,49,50,51,52,53,54,58,60]
def tls(x, y):
    xm, ym = x.mean(), y.mean(); _, _, vt = np.linalg.svd(np.stack([x-xm, y-ym]).T, full_matrices=False)
    return vt[0][1]/vt[0][0]
frames = {}
def frame(sub):
    if sub not in frames:
        fixed = sitk.ReadImage(str(ALIGN/sub/'target_mag_e1.nii.gz'), sitk.sitkFloat32)
        dseg = np.rint(sitk.GetArrayFromImage(sitk.ReadImage(str(ALIGN/sub/'dseg.nii.gz')))).astype(int)
        frames[sub] = (fixed, dseg)
    return frames[sub]
def load_t(acq, kind, name, fixed, interp):
    img = sitk.ReadImage(str(W/'out'/acq/kind/f'{name}.nii.gz'), sitk.sitkFloat32)
    tfm = sitk.ReadTransform(str(ALIGN/f'{acq}.tfm'))
    return sitk.GetArrayFromImage(sitk.Resample(img, fixed, tfm, interp, 0.0))
def roi_means(chi, region, dseg, min_cov, ref_region):
    ref = chi[ref_region].mean(); out = {}
    for lab in ROI:
        m = dseg == lab
        if m.sum() < 50: continue
        if (m & region).sum() / m.sum() < min_cov: continue
        out[lab] = chi[m & region].mean() - ref
    return out
def fit(a, b):
    k = sorted(set(a) & set(b))
    if len(k) < 8: return None, len(k)
    return float(tls(np.array([b[i] for i in k]), np.array([a[i] for i in k]))), len(k)   # scan = a * ref
res = []
for scan, ref, kind in PAIRS:
    sub = scan.split('-')[0]; fixed, dseg = frame(sub); brain = dseg > 0
    # native-space mask retention + rim metrics for the scan
    base_n = (nib.load(str(W/'out'/scan/'masks/base.nii.gz')).get_fdata() > 0.5)
    ret = {v: float((nib.load(str(W/'out'/scan/f'masks/{v}.nii.gz')).get_fdata() > 0.5).sum() / base_n.sum()) for v in V}
    for fm, bfr in itertools.product(['romeo', 'laplacian'], ['iharperella', 'harperella']):
        name = lambda v: f'{fm}_{bfr}_{v}'
        if not all((W/'out'/a/'chi'/f'{name(v)}.nii.gz').exists() for a in (scan, ref) for v in V):
            print('missing', scan, fm, bfr); continue
        chi = {(a, v): load_t(a, 'chi', name(v), fixed, sitk.sitkLinear) for a in (scan, ref) for v in V}
        val = {(a, v): load_t(a, 'dmask', name(v), fixed, sitk.sitkNearestNeighbor) > 0.5 for a in (scan, ref) for v in V}
        common = brain.copy()
        for k in val: common &= val[k]
        # native-space rim metrics (scan only): shell = outer 3 voxels of the native common support
        nat = {v: nib.load(str(W/'out'/scan/'chi'/f'{name(v)}.nii.gz')).get_fdata(dtype=np.float32) for v in V}
        ncom = np.ones_like(base_n)
        for v in V: ncom &= nib.load(str(W/'out'/scan/'dmask'/f'{name(v)}.nii.gz')).get_fdata() > 0.5
        core = ndi.binary_erosion(ncom, iterations=3); shell = ncom & ~core
        for v in V:
            a_c, n_c = fit(roi_means(chi[(scan, v)], common, dseg, 0.5, common),
                           roi_means(chi[(ref, v)], common, dseg, 0.5, common))
            own_s = val[(scan, v)] & brain; own_r = val[(ref, v)] & brain
            a_o, n_o = fit(roi_means(chi[(scan, v)], own_s, dseg, 0.9, own_s), roi_means(chi[(ref, v)], own_r, dseg, 0.9, own_r))
            x = nat[v]; cm = np.median(x[core])
            own = nib.load(str(W/'out'/scan/'dmask'/f'{name(v)}.nii.gz')).get_fdata() > 0.5
            oshell = own & ~ndi.binary_erosion(own, iterations=3)
            res.append(dict(scan=scan, ref=ref, kind=kind, fm=fm, bfr=bfr, variant=v, retention=ret[v],
                            common_vox=int(common.sum()), a_common=a_c, n_roi_common=n_c, a_own=a_o, n_roi_own=n_o,
                            shell_sd=float(np.std(x[shell])), shell_p1=float(np.percentile(x[shell]-cm, 1)),
                            shell_p99=float(np.percentile(x[shell]-cm, 99)), core_sd=float(np.std(x[core])),
                            ownrim_sd=float(np.std(x[oshell])), ownrim_p1=float(np.percentile(x[oshell]-np.median(x[own]), 1))))
        print(scan, fm, bfr, ' '.join(f"{r['variant']}:{abs(r['a_common']-1)*100:.1f}" for r in res[-len(V):] if r['a_common'] is not None), flush=True)
(W/'score.json').write_text(json.dumps(res, indent=1))
print('wrote', len(res))
