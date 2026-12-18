import json, base64, statistics as st, collections, shutil
from pathlib import Path
R = json.load(open('results/score.json'))
OUT = Path.home()/'onedrive/qsmxt-ecosystem/2026-11-20-signal-erode-emtp'; OUT.mkdir(parents=True, exist_ok=True)
V = ['base','e1','e3','seL','seD','seS','seD3']
VL = {'base':'none','e1':'erode 1','e3':'erode 3','seL':'SE 0.70:3:1','seD':'SE 0.80:5:1 (default)','seS':'SE 0.85:8:1','seD3':'SE 0.80:5:3'}
LBL = {'s003001-site3-mr750w-bridge-run1':'s003001 GE bridge r1 vs home bridge','s003001-site3-mr750w-local-run2':'s003001 GE local r2 vs bridge',
 's005002-site5-mr750-bridge-run2':'s005002 GE bridge r2 vs home bridge','s005001-site1-elition-local-run1':'s005001 Philips local r1 vs bridge',
 's006001-site6-ingenia-bridge-run3':'s006001 Philips bridge r3 vs home bridge','s005001-site5-prisma-local-run3':'s005001 Siemens local r3 vs bridge',
 's003001-site3-prisma-bridge-run2':'s003001 Siemens bridge r2 vs home bridge','s002001-site2-skyra-local-run3':'s002001 Siemens single-echo local r3 vs bridge',
 's002001-site2-cimax-local-run2':'s002001 Siemens single-echo local r2 vs bridge','s004001-site4-skyra-local-run1':'s004001 Siemens local (1x1x2 mm) r1 vs bridge'}
T = collections.defaultdict(dict)
for r in R: T[(r['scan'], r['fm'], r['bfr'])][r['variant']] = r
d = lambda r: 100*abs(r['a_common']-1)
def cell(vals, i):
    m = min(vals); return f'<td class="{"best" if vals[i]==m else ""}">{vals[i]:.1f}</td>'
h = ['<!doctype html><meta charset="utf-8"><title>Signal-erode before HARPERELLA</title><style>body{font-family:system-ui,sans-serif;max-width:1500px;margin:auto;padding:16px;background:#fff;color:#111}table{border-collapse:collapse;font-size:13px;margin:8px 0}td,th{border:1px solid #ccc;padding:3px 7px;text-align:right}td:first-child,th:first-child{text-align:left}.best{background:#cfe8cf;font-weight:600}img{max-width:100%}h2{margin-top:28px}</style>',
 '<h1>Signal-gated erosion vs plain erosion before (i)HARPERELLA: EMTP problem scans</h1>',
 '<p>10 travelling-head acquisitions where (i)HARPERELLA without extra erosion agreed worst (J4 update-B payload), each paired with its bridge (locals) or home-scanner bridge (travelling bridges), same run. ROMEO or Laplacian field map, iHARPERELLA or HARPERELLA, then RTS (QSM-CI qsmxt image d9e80a9b, the J4 build). The extra erosion is applied to the packed mask (which is already HD-BET + signal-erode 0.80:5:1 from packing) before BFR only; the field map uses the unchanged mask, as in the campaign erode variants. SE = <code>signal-erode:threshold:depth_cap:global_erosions</code>.</p>',
 '<p><b>Common region:</b> every variant of BOTH acquisitions of a pair resampled to the subject frame and intersected (plus SynthSeg brain); ROI means (25 SynthSeg ROIs, ROI kept if &ge;50% inside) minus the common-region mean; orthogonal fit scan = a·ref. Numbers are |a&minus;1| in percentage points; green = best in row.</p>']
h.append('<h2>Summary: median |a&minus;1| (pp) over the 10 pairs</h2><table><tr><th>field map / BFR</th>'+''.join(f'<th>{VL[v]}</th>' for v in V)+'</tr>')
for fm in ['romeo','laplacian']:
    for b in ['iharperella','harperella']:
        vals = [st.median(d(x[v]) for k, x in T.items() if k[1]==fm and k[2]==b) for v in V]
        h.append(f'<tr><td>{fm} / {b}</td>'+''.join(cell(vals,i) for i in range(len(V)))+'</tr>')
allv = [st.median(d(x[v]) for x in T.values()) for v in V]
h.append('<tr><td><b>all 40 rows</b></td>'+''.join(cell(allv,i) for i in range(len(V)))+'</tr>')
ret = [100*st.median(x[v]['retention'] for x in T.values()) for v in V]
h.append('<tr><td>mask kept, % of packed mask</td>'+''.join(f'<td>{x:.1f}</td>' for x in ret)+'</tr>')
for m, lab in [('shell_sd','rim SD, outer 3 vox of common support (ppm)'),('shell_p1','rim 1st percentile vs core median (ppm)')]:
    h.append(f'<tr><td>{lab}</td>'+''.join(f'<td>{st.median(x[v][m] for x in T.values()):.4f}</td>' for v in V)+'</tr>')
h.append('</table>')
h.append('<h2>Per pair</h2><table><tr><th>pair</th><th>FM</th><th>BFR</th>'+''.join(f'<th>{VL[v]}</th>' for v in V)+'</tr>')
for (s, fm, b), x in T.items():
    vals = [d(x[v]) for v in V]
    h.append(f'<tr><td>{LBL[s]}</td><td>{fm}</td><td>{b}</td>'+''.join(cell(vals,i) for i in range(len(V)))+'</tr>')
h.append('</table>')
h.append('<h2>Images (inferior axial + parasagittal; base / erode 1 / erode 3 / SE default / SE 0.80:5:3)</h2>')
F = Path('figs'); desc = {'scan1':'s005001 Siemens local','scan2':'s003001 GE bridge (travelling)','scan3':'s006001 Philips bridge (travelling)','scan4':'s004001 Siemens local, 2 mm slices'}
for p in sorted(F.glob('*.png'), key=lambda p: (p.name.split('-')[1], p.name)):
    shutil.copy(p, OUT/p.name)
    h.append(f'<h3>{desc[p.name.split("-")[1]]}: {p.stem.split("-",2)[2]}</h3><img src="data:image/png;base64,{base64.b64encode(p.read_bytes()).decode()}">')
(OUT/'signal-erode-vs-erode.html').write_text('\n'.join(h))
print(OUT)
