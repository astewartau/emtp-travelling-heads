"""Figures for the EMTP simulated-protocols deck. Reuses the definitions of
$EMTP_WORK/2026-12-01-simprot-pilot/campaign/analyse_campaign.py (same pairs, same fit, same caps).
usage: simfigs.py <campaign dir> <out dir>"""
import sys, csv, gzip, itertools, collections, statistics as st, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CAMP, OUT = sys.argv[1], sys.argv[2]
MF = '$EMTP_WORK/2026-10-27-v12/meeting-figs'
DATA = MF + '/repo-v12/data'
MIN_PAIR_ROIS, CAP = 8, 2.0
BLUE, ORANGE, INK, SOFT, LINE, BG = '#1F5FA8', '#B4501F', '#14213D', '#4A5568', '#D3D0C6', '#F7F6F2'
PROTS = ['sim2mm', 'simse17', 'simukb', 'simde']
NAME = {'sim2mm': '2 mm', 'simse17': 'Single echo', 'simukb': 'UKB-like', 'simde': 'Dual echo'}
PIPE = 'laplacian-qsmrs.sti+vsharp-qsmrs+ilsqr-qsmrs'

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 15, 'axes.edgecolor': LINE,
    'axes.labelcolor': SOFT, 'xtick.color': SOFT, 'ytick.color': SOFT, 'axes.titlecolor': INK,
    'axes.titlesize': 17, 'axes.titleweight': 'bold', 'axes.spines.top': False, 'axes.spines.right': False,
    'figure.facecolor': BG, 'axes.facecolor': BG, 'savefig.facecolor': BG})

def fit(x, y):
    xm, ym = x.mean(), y.mean(); _, _, vt = np.linalg.svd(np.stack([x-xm, y-ym]).T, full_matrices=False)
    return vt[0,1]/vt[0,0]

ALL = [l.strip() for l in open(MF+'/simset_61.txt') if l.strip()]
assert PIPE in ALL
PS = set(ALL)
vals = collections.defaultdict(dict)
with gzip.open(DATA+'/regional_chi.csv.gz', 'rt') as f:
    for r in csv.DictReader(f):
        if r['pipeline'] in PS and '-bridge-' in r['acquisition'] and r['acquisition'].startswith('s00'):
            vals[(r['pipeline'], r['acquisition'])][r['label']] = float(r['mean_ppm'])
for r in csv.DictReader(open(CAMP+'/sim_rois.csv')):
    if r['pipeline'] in PS: vals[(r['pipeline'], r['acquisition'])][r['label']] = float(r['mean_ppm'])
order = {}
for a in csv.DictReader(open(DATA+'/acquisitions.csv')):
    if a['protocol'] == 'bridge': order[(a['subject'], a['scanner'])] = int(a['scanner_order'])
subj_sc = collections.defaultdict(list)
for (s, sc), o in sorted(order.items(), key=lambda kv: (kv[0][0], kv[1], kv[0][1])): subj_sc[s].append(sc)
SUBJ = sorted(subj_sc)
R = (1, 2, 3)
A = lambda s, sc, p, k: f'{s}-{sc}-{p}-run{k}'
cache = {}
def dev(p, ax, ay):
    key = (p, ax, ay)
    if key not in cache:
        vx, vy = vals.get((p, ax)), vals.get((p, ay)); out = None
        if vx and vy:
            c = sorted(set(vx) & set(vy))
            if len(c) >= MIN_PAIR_ROIS:
                x = np.array([vx[k] for k in c]); y = np.array([vy[k] for k in c])
                if x.std() > 1e-6 and y.std() > 1e-6:
                    a = fit(x, y)
                    if abs(a-1) <= CAP: out = abs(a-1)
        cache[key] = out
    return cache[key]
def inter_keys(subjects):
    return [(s, sa, sb, i, j) for s in subjects for sa, sb in itertools.combinations(subj_sc[s], 2) for i in R for j in R]
def inter_pairs(p, prot, subjects):
    b, m, k = [], [], []
    for key in inter_keys(subjects):
        s, sa, sb, i, j = key
        db = dev(p, A(s,sa,'bridge',i), A(s,sb,'bridge',j)); dm = dev(p, A(s,sa,prot,i), A(s,sb,prot,j))
        if db is not None and dm is not None: b.append(db); m.append(dm); k.append(key)
    return b, m, k

rows = list(csv.DictReader(open(CAMP+'/per_pipeline.csv')))
check = {}

# --- Fig 1: per-pipeline scatter, bridge vs simulated inter-scanner, 4 panels
fig, axs = plt.subplots(1, 4, figsize=(16.64, 6.2), sharex=True, sharey=True)
lo, hi = 1.5, 60
for ax, prot in zip(axs, PROTS):
    rr = [r for r in rows if r['protocol'] == prot and r['inter_bridge'] and r['inter_sim']]
    x = np.array([float(r['inter_bridge']) for r in rr]); y = np.array([float(r['inter_sim']) for r in rr])
    fl = np.array([bool(r['flag']) for r in rr])
    ax.fill_between([lo, hi], [lo, hi], [hi, hi], color=BLUE, alpha=0.07, lw=0)
    ax.plot([lo, hi], [lo, hi], color=SOFT, lw=1.2, ls='--')
    cl = (y > hi) | (x > hi)
    xc, yc = np.clip(x, lo, hi*0.97), np.clip(y, lo, hi*0.97)
    ax.scatter(xc[~fl & ~cl], yc[~fl & ~cl], s=70, color=ORANGE, edgecolor=BG, lw=1.5, zorder=3)
    if (fl & ~cl).any():
        ax.scatter(xc[fl & ~cl], yc[fl & ~cl], s=70, facecolor='none', edgecolor=ORANGE, lw=1.6, zorder=3)
    if cl.any():
        ax.scatter(xc[cl], yc[cl], s=90, marker='^', facecolor='none' if fl[cl].all() else ORANGE, edgecolor=ORANGE, lw=1.6, zorder=3)
        check['clipped_'+prot] = int(cl.sum())
    share = 100*np.mean(x < y)
    check[prot] = dict(n=len(x), share=round(share), med_b=round(float(np.median(x)), 1), med_s=round(float(np.median(y)), 1))
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ticks = [2, 5, 10, 20, 50]
    ax.set_xticks(ticks); ax.set_xticklabels([f'{t}' for t in ticks]); ax.set_yticks(ticks); ax.set_yticklabels([f'{t}' for t in ticks])
    ax.minorticks_off()
    ax.set_title(NAME[prot], loc='left')
    ax.text(0.04, 0.96, f'bridge better\nin {share:.0f} %', transform=ax.transAxes, va='top', color=BLUE, fontsize=15, fontweight='bold',
            bbox=dict(boxstyle='round,pad=0.3', facecolor=BG, edgecolor='none', alpha=0.9), zorder=5)
    ax.text(0.96, 0.04, 'simulated\nbetter', transform=ax.transAxes, ha='right', va='bottom', color=SOFT, fontsize=14)
    ax.set_xlabel('Bridge, inter-scanner |a−1| %')
axs[0].set_ylabel('Simulated, inter-scanner |a−1| %')
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([], [], marker='o', ls='', color=ORANGE, mec=BG, ms=10, label='One pipeline'),

    Line2D([], [], marker='^', ls='', mfc='none', mec=ORANGE, mew=1.6, ms=10, label='Off the scale (> 60 %)')],
    loc='lower center', ncol=2, frameon=False, fontsize=15, bbox_to_anchor=(0.5, 0))
fig.tight_layout(w_pad=1.5, rect=(0, 0.08, 1, 1))
fig.savefig(OUT+'/fig1_scatter.png', dpi=150)
plt.close(fig)

# --- Fig 2: pair-level box plots for one pipeline
fig, ax = plt.subplots(figsize=(16.64, 6.2))
data, pos, cols, labs = [], [], [], []
for i, prot in enumerate(PROTS):
    b, m, _ = inter_pairs(PIPE, prot, SUBJ)
    b, m = 100*np.array(b), 100*np.array(m)
    data += [b, m]; pos += [3*i, 3*i+1]; cols += [BLUE, ORANGE]
    check['fig2_'+prot] = dict(clipped=int((m > 39.5).sum() + (b > 39.5).sum()), n=len(b), med_b=round(float(np.median(b)), 1), med_s=round(float(np.median(m)), 1))
    rng = np.random.default_rng(0)
    for d, p, c in ((b, 3*i, BLUE), (m, 3*i+1, ORANGE)):
        ax.scatter(p + rng.uniform(-0.28, 0.28, len(d)), np.clip(d, 0, 39.5), s=12, color=c, alpha=0.35, lw=0, zorder=2)
bp = ax.boxplot(data, positions=pos, widths=0.7, showfliers=False, patch_artist=True, zorder=3,
                medianprops=dict(color=INK, lw=2.5), whiskerprops=dict(color=SOFT, lw=1.5), capprops=dict(color=SOFT, lw=1.5))
for patch, c in zip(bp['boxes'], cols):
    patch.set_facecolor(c); patch.set_alpha(0.35); patch.set_edgecolor(c); patch.set_linewidth(2)
ax.set_xticks([3*i+0.5 for i in range(4)]); ax.set_xticklabels([NAME[p] for p in PROTS], fontsize=17, color=INK)
ax.tick_params(axis='x', length=0)
ax.set_ylim(0, 40); ax.set_ylabel('Inter-scanner |a−1| %, per scan pair')
ax.yaxis.grid(True, color=LINE, lw=0.8); ax.set_axisbelow(True)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(facecolor=BLUE, alpha=0.5, edgecolor=BLUE, label='Bridge at both sites'),
                   Patch(facecolor=ORANGE, alpha=0.5, edgecolor=ORANGE, label='Simulated protocol at both sites')],
          loc='upper left', frameon=False, fontsize=15, ncol=2)
fig.tight_layout()
fig.savefig(OUT+'/fig2_box.png', dpi=150)
plt.close(fig)

# --- Fig 3: regional chi, scanner A vs scanner B, bridge vs UKB-like, one representative pair
b, m, keys = inter_pairs(PIPE, 'simukb', SUBJ)
b, m = np.array(b), np.array(m)
score = np.abs(b - np.median(b))/np.median(b) + np.abs(m - np.median(m))/np.median(m)
s, sa, sb, i, j = keys[int(np.argmin(score))]
fig, axs = plt.subplots(1, 2, figsize=(13, 6.6))
for ax, prot, col, title in ((axs[0], 'bridge', BLUE, 'Bridge protocol at both sites'), (axs[1], 'simukb', ORANGE, 'UKB-like protocol at both sites')):
    vx, vy = vals[(PIPE, A(s,sa,prot,i))], vals[(PIPE, A(s,sb,prot,j))]
    c = sorted(set(vx) & set(vy)); x = 1000*np.array([vx[k] for k in c]); y = 1000*np.array([vy[k] for k in c])
    a = fit(x, y)
    r0, r1 = min(x.min(), y.min()), max(x.max(), y.max()); pad = 0.06*(r1 - r0); lim = (r0 - pad, r1 + pad)
    ax.plot(lim, lim, color=SOFT, lw=1.2, ls='--')
    t = np.array(lim); ax.plot(t, y.mean() + a*(t - x.mean()), color=col, lw=2.5)
    ax.scatter(x, y, s=70, color=col, edgecolor=BG, lw=1.5, zorder=3)
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect('equal')
    ax.set_title(title, loc='left')
    ax.text(0.04, 0.95, f'slope a = {a:.3f}\n|a−1| = {100*abs(a-1):.1f} %', transform=ax.transAxes, va='top', color=col, fontsize=16, fontweight='bold')
    ax.set_xlabel('Regional χ, site A (ppb)')
    check['fig3_'+prot] = dict(a=round(a, 4), n_roi=len(c))
axs[0].set_ylabel('Regional χ, site B (ppb)')
check['fig3_pair'] = dict(subject=s, scanners=[sa.split('-')[0], sb.split('-')[0]], runs=[i, j])
fig.tight_layout(w_pad=3)
fig.savefig(OUT+'/fig3_regional.png', dpi=150)
plt.close(fig)

# --- Fig 4: leave-one-subject-out, bridge-better share per fold
fig, ax = plt.subplots(figsize=(16.64, 5.2))
for i, prot in enumerate(PROTS):
    shares = []
    for hold in SUBJ:
        keep = [x for x in SUBJ if x != hold]; ok = []
        for p in ALL:
            bb, mm, _ = inter_pairs(p, prot, keep)
            if bb: ok.append(st.median(bb) < st.median(mm))
        shares.append(100*np.mean(ok))
    check['fig4_'+prot] = [round(x) for x in shares]
    ax.plot([min(shares), max(shares)], [i, i], color=LINE, lw=10, solid_capstyle='round', zorder=1)
    win = min(shares) > 50
    ax.scatter(shares, [i]*len(shares), s=110, color=BLUE if win else SOFT, edgecolor=BG, lw=1.5, zorder=3)
    ax.text(max(shares) + 1.5, i, 'bridge better in every fold' if win else 'no consistent winner', va='center',
            color=BLUE if win else SOFT, fontsize=15, fontweight='bold' if win else 'normal')
ax.axvline(50, color=SOFT, lw=1.2, ls='--')
ax.text(50.8, 3.45, 'no difference', color=SOFT, fontsize=14)
ax.set_yticks(range(4)); ax.set_yticklabels([NAME[p] for p in PROTS], fontsize=17, color=INK)
ax.tick_params(axis='y', length=0)
ax.set_xlim(20, 115); ax.set_xticks(range(20, 101, 10)); ax.set_ylim(3.7, -0.6)
ax.set_xlabel('Pipelines where the bridge agrees better across scanners (%), one dot per left-out subject')
ax.xaxis.grid(True, color=LINE, lw=0.8); ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig(OUT+'/fig4_loso.png', dpi=150)
plt.close(fig)

print(json.dumps(check, indent=1))
