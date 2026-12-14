import sys, csv, gzip, collections, numpy as np
exec(open('analyse.py').read().split("R = (1, 2, 3)")[0].replace("PIPES = sys.argv[2].split(',') if len(sys.argv) > 2 else None","PIPES=None"))
R=(1,2,3)
for p in ['romeo-qsmrs+vsharp-qsmrs+rts-qsmrs','romeo-qsmrs+vsharp-qsmrs+ilsqr-qsmrs','laplacian-qsmrs+vsharp-qsmrs+rts-qsmrs','romeo-qsmrs+pdf-qsmrs.parity+rts-qsmrs']:
    for sc in ('prisma','cimax','skyra'):
        s=f's002001-site2-{sc}'
        a=lambda pr,k: f"{s}-{pr}-run{k}"
        f=lambda prs: np.round([pair(p,x,y) or np.nan for x,y in prs],3).tolist()
        print(p[:40], sc, 'se17vsB', f([(a('bridge',j),a('simse17',k)) for k in R for j in R if j!=k]), 'locvsB', f([(a('bridge',k),a('local',k)) for k in R]))
