import SimpleITK as sitk, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import os
A=os.environ['EMTP_ALIGN']  # per-subject registration frames (QSM-CI repro_eval.py register/seg)
fixed=sitk.ReadImage(f'{A}/s005002/target_mag_e1.nii.gz',sitk.sitkFloat32)
seg=sitk.GetArrayFromImage(sitk.ReadImage(f'{A}/s005002/dseg.nii.gz'))
z=int(np.argmax(((seg==13)|(seg==52)).sum((1,2))))
brain=seg>0; ys,xs=np.where(brain[z]); pad=6
ys0,ys1,xs0,xs1=max(ys.min()-pad,0),ys.max()+pad,max(xs.min()-pad,0),xs.max()+pad
print('slice',z,'shape',seg.shape)
def load(acq,pl):
    im=sitk.ReadImage(f"{acq}__{pl.replace('+','_')}.nii.gz",sitk.sitkFloat32)
    tfm=sitk.ReadTransform(f'{A}/{acq}.tfm')
    arr=sitk.GetArrayFromImage(sitk.Resample(im,fixed,tfm,sitk.sitkLinear,0.0))
    return np.flipud(arr[z,ys0:ys1,xs0:xs1])
BG='#F7F7F4'
def strip(panels,fn,rows=1,vmin=-0.1,vmax=0.2,rowlabels=None):
    cols=len(panels)//rows
    fig,ax=plt.subplots(rows,cols,figsize=(3.2*cols+(1.4 if rowlabels else 0),3.6*rows+0.3),facecolor=BG,squeeze=False)
    for i,(title,img) in enumerate(panels):
        a=ax[i//cols][i%cols]; im=a.imshow(img,cmap='gray',vmin=vmin,vmax=vmax); a.set_xticks([]); a.set_yticks([])
        for s in a.spines.values(): s.set_visible(False)
        a.set_title(title,fontsize=15,color='#1F2933')
        if rowlabels and i%cols==0: a.set_ylabel(rowlabels[i//cols],fontsize=15,color='#1F2933')
    cb=fig.colorbar(im,ax=ax.ravel().tolist(),fraction=0.02,pad=0.02); cb.set_label('χ (ppm)',fontsize=13,color='#1F2933'); cb.ax.tick_params(labelsize=11)
    fig.savefig(fn,dpi=150,facecolor=BG,bbox_inches='tight'); plt.close(fig)
acqs=[('Philips Achieva','s005002-site1-achieva-bridge-run1'),('GE MR750','s005002-site5-mr750-bridge-run1'),('Siemens Prisma','s005002-site5-prisma-bridge-run1')]
strip([(n,load(a,'romeo-qsmrs+vsharp-sti+lpcnn')) for n,a in acqs],'scanners.png')
strip([(n,load(a,'laplacian-qsmrs+pdf-qsmrs+tv-qsmrs')) for n,a in acqs]+[(n,load(a,'romeo-qsmrs+pdf-qsmrs+tv-qsmrs')) for n,a in acqs],'ge_pdf.png',rows=2,rowlabels=['Laplacian + PDF + TV','ROMEO + PDF + TV'])
dn=[('WH-QSM','whqsm-qsmrs'),('RTS','rts-qsmrs'),('QSMnet+','qsmnet-plus'),('QSMGAN','qsmgan')]
strip([(n,load(acqs[0][1],'romeo-qsmrs+vsharp-sti+'+d)) for n,d in dn],'dipoles.png')
