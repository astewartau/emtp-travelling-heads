import sys, nibabel as nib, numpy as np
m = nib.load(sys.argv[1]); a = np.asanyarray(m.dataobj).astype(np.float32)
if a.ndim == 4: a = np.sqrt((a ** 2).sum(-1))
nib.save(nib.Nifti1Image(a, m.affine), sys.argv[2])
