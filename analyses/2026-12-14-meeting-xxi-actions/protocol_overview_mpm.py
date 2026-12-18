"""Meeting XXI action 1: the 30 Nov protocol overview (protocol_overview.png, made by
$EMTP_WORK/2026-10-27-v12/meeting-figs/goodalgo/povw/po_bip.py via run_bip.py) plus a panel with Site 2's
multi-parameter mapping (MPM) acquisitions (T1w, PDw, MTw), which were acquired but not used for QSM.

Usage: fill mpm_params.csv (copy of mpm_params.template.csv; values from the MPM sidecars, see
extract_mpm_bunya.sh), then
  python3 protocol_overview_mpm.py mpm_params.csv
Writes protocol_overview_mpm.png in this folder. Never overwrites the deck figure."""
import sys, pathlib
import matplotlib; matplotlib.use('Agg')
import pandas as pd
G = pathlib.Path('$EMTP_WORK/2026-10-27-v12/meeting-figs/goodalgo')
sys.path[:0] = [str(G / 'repo-v12/figures/src'), str(G / 'repo-v12/analysis'), str(G / 'povw')]
import followup_plots as F
import po_bip as po
import matplotlib.pyplot as plt

here = pathlib.Path(__file__).resolve().parent
m = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else here / 'mpm_params.csv')
need = ['n_echoes', 'te_first_ms', 'tr_ms', 'flip_angle_deg', 'voxel_x_mm', 'voxel_y_mm', 'voxel_z_mm']
missing = m[need].isna().any(axis=1)
if missing.any():
    sys.exit(f'mpm_params: missing values for {list(m.contrast[missing])}; fill them from the sidecars first')

fig = po.make()
ax = fig.axes[0]
nrows = 2 * len(po.NAME)
y0 = nrows + 3.2                      # below the deck figure's footnotes
xs = [po.X0]
for w in po.CW[:-1]:
    xs.append(xs[-1] + w)
heads = ['Echoes', 'TE (ms)', 'ΔTE', 'TR', 'Flip', 'Voxel (mm)', 'Vol. (mm³)', 'MT pulse', '', 'Min']
ax.text(0.05, y0, 'S2 multi-parameter mapping (MPM), acquired in the same sessions; not used for QSM', fontsize=10.5,
        weight='bold', color=F.INK, va='center')
for x, h in zip(xs, heads):
    ax.text(x + 0.05, y0 + 0.8, h, fontsize=9.5, weight='bold', color=F.INK, va='center')
for i, r in enumerate(m.itertuples()):
    y = y0 + 1.6 + i
    te = f'{r.te_first_ms:g}–{r.te_last_ms:g}' if r.n_echoes > 1 else f'{r.te_first_ms:g}'
    dte = f'{r.delta_te_ms:g}' if r.n_echoes > 1 and pd.notna(r.delta_te_ms) else '–'
    vox = '×'.join(f'{v:g}' for v in (r.voxel_x_mm, r.voxel_y_mm, r.voxel_z_mm))
    vol = f'{r.voxel_x_mm * r.voxel_y_mm * r.voxel_z_mm:.2f}'
    mt = str(r.mt_pulse) if pd.notna(r.mt_pulse) else ('–' if r.contrast != 'MTw' else '·')
    mins = f'~{r.acq_min:.0f}' if pd.notna(r.acq_min) else '·'
    ax.text(0.05, y + 0.5, f'{r.contrast}', fontsize=9.5, weight='bold', color=F.INK, va='center')
    ax.text(1.0, y + 0.5, str(r.scanner), fontsize=8.5, color=F.INK2, va='center')
    for x, t in zip(xs, [str(int(r.n_echoes)), te, dte, f'{r.tr_ms:g}', f'{r.flip_angle_deg:g}', vox, vol, mt, '', mins]):
        ax.text(x + 0.05, y + 0.5, t, fontsize=9.5, color=F.GREY if t in ('·', '–') else F.INK, va='center')
ybot = y0 + 1.6 + len(m) + 0.3
ax.text(0.05, ybot, 'MPM: three multi-echo spoiled-gradient-echo scans weighted by T1 (high flip), PD (low flip) and MT '
        '(MT pre-pulse). Site 2 Prisma only; same in runs 1–3. CAIPIRINHA 2×2, LORAKS reconstruction.\n'
        '* MT pulse offset, angle and duration are not recorded in the sidecars. '
        'Min estimated as TR × 304 × 224 / 4. Source: ' + '; '.join(sorted(set(m.source.dropna().astype(str)))), fontsize=8.5,
        color=F.INK2, va='top')
lo, hi = ax.get_ylim()
ax.set_ylim(ybot + 1.0, hi)
fig.set_size_inches(15.6, 9.6 * (ybot + 1.0 - hi) / (lo - hi))
fig.savefig(here / 'protocol_overview_mpm.png', dpi=200, bbox_inches='tight', facecolor='white')
print('wrote', here / 'protocol_overview_mpm.png')
