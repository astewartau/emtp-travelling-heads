# dipole input mask = BFR mask AND local field != 0 (QSM-CI pipeline.py _valid_mask)
import sys, nibabel as nib, numpy as np
m = nib.load(sys.argv[1]); lf = np.asanyarray(nib.load(sys.argv[2]).dataobj)
v = (np.asanyarray(m.dataobj) > 0.5) & np.isfinite(lf) & (np.abs(lf) > 0)
if v.sum() == 0: v = np.asanyarray(m.dataobj) > 0.5
nib.save(nib.Nifti1Image(v.astype(np.uint8), m.affine), sys.argv[3])
