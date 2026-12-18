#!/usr/bin/env python3
"""Identifier-free PNGs: chi (native space) for chosen variants, axial + sagittal, per scan.
argv: out_dir fm bfr variants(comma) scan1 [scan2 ...]  -> <out_dir>/<scan-number>-<k>.png"""
import sys
from pathlib import Path
import numpy as np, nibabel as nib, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
W = Path('$EMTP_SCRATCH/signal-erode-emtp')
out, fm, bfr, vs = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4].split(',')
out.mkdir(parents=True, exist_ok=True)
LAB = {'base': 'no extra erosion', 'e1': 'erode 1', 'e3': 'erode 3', 'seL': 'signal-erode 0.70:3:1',
       'seD': 'signal-erode 0.80:5:1 (default)', 'seS': 'signal-erode 0.85:8:1', 'seD3': 'signal-erode 0.80:5:3'}
for k, scan in enumerate(sys.argv[5:]):
    imgs = [nib.as_closest_canonical(nib.load(str(W/'out'/scan/'chi'/f'{fm}_{bfr}_{v}.nii.gz'))) for v in vs]
    base = nib.as_closest_canonical(nib.load(str(W/'out'/scan/'masks/base.nii.gz'))).get_fdata() > 0.5
    zooms = imgs[0].header.get_zooms()[:3]
    idx = np.argwhere(base); c = idx.mean(0).astype(int); lo = idx.min(0)
    # axial slice through the inferior third (skull base / orbitofrontal), sagittal 12 mm off midline
    z = int(lo[2] + 0.30 * (idx[:, 2].max() - lo[2])); x = int(c[0] + 12 / zooms[0])
    fig, ax = plt.subplots(2, len(vs), figsize=(3.2*len(vs), 6.6), facecolor='black')
    for j, (v, im) in enumerate(zip(vs, imgs)):
        a = im.get_fdata(dtype=np.float32)
        for i, (sl, asp) in enumerate([(a[:, :, z].T, zooms[1]/zooms[0]), (a[x, :, :].T, zooms[2]/zooms[1])]):
            ax[i, j].imshow(sl, cmap='gray', vmin=-0.12, vmax=0.12, origin='lower', aspect=asp, interpolation='nearest')
            ax[i, j].axis('off')
        ax[0, j].set_title(LAB.get(v, v), color='white', fontsize=10)
    fig.suptitle(f'{scan.split("-")[0]} scan {k+1}: {fm.upper()} -> {bfr} -> RTS, chi [-0.12, 0.12] ppm', color='white')
    fig.tight_layout(); fig.savefig(out/f'{scan.split("-")[0]}-scan{k+1}-{fm}-{bfr}.png', dpi=90, facecolor='black'); plt.close(fig)
    print('wrote', scan)
