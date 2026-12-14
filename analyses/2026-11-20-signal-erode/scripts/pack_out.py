# chi (float) -> int16 (slope 5e-5 ppm) + the dipole's valid mask (uint8)
import sys, nibabel as nib, numpy as np
chi_p, dm_p, out_chi, out_dm = sys.argv[1:5]
c = nib.load(chi_p); a = np.asanyarray(c.dataobj).astype(np.float32)
dm = nib.load(dm_p); d = np.asanyarray(dm.dataobj) > 0.5
v = d & np.isfinite(a) & (a != 0)
q = np.clip(np.rint(np.where(v, a, 0) / 5e-5), -32767, 32767).astype(np.int16)
img = nib.Nifti1Image(q, c.affine); img.header.set_slope_inter(5e-5, 0); nib.save(img, out_chi)
nib.save(nib.Nifti1Image(v.astype(np.uint8), c.affine), out_dm)
