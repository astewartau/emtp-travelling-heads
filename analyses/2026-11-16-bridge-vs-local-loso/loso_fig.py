import sys
import pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
t = pd.read_csv(sys.argv[1]); out = sys.argv[2]
B, L, INK, MUTED = '#2a78d6', '#eb6834', '#0b0b0b', '#52514e'
rows = [('different', 'full', '', 'All 4 subjects (#14 headline)')]
for s in ['s002001', 's004001', 's005001', 's005002']:
    rows.append(('different', 'drop', s, f'without {s}' + (' (site 2)' if s == 's002001' else '')))
for s in ['s002001', 's004001', 's005001', 's005002']:
    rows.append(('different', 'only', s, f'{s} only' + (' (site 2)' if s == 's002001' else '')))
rows.append(('similar', 'full', '', 'Similar locals only (2 subjects)'))
fig, axes = plt.subplots(1, 2, figsize=(8, 5.6), sharey=True, facecolor='#fcfcfb')
for ax, pn, title in zip(axes, ['all', 'top10'], ['All 996 pipelines', 'Top 10% by simulation XSIM (54)']):
    ax.set_facecolor('#fcfcfb')
    for i, (sp, mode, s, lab) in enumerate(rows):
        r = t[(t.pipelines == pn) & (t.split == sp) & (t['mode'] == mode) & (t.subject.fillna('') == s)].iloc[0]
        y = -i - (0.6 if i >= 5 else 0) - (0.6 if i >= 9 else 0)
        ax.plot([r.bridge_pct, r.local_pct], [y, y], color='#c3c2b7', lw=2, zorder=1)
        ax.scatter([r.bridge_pct], [y], s=60, color=B, zorder=2, edgecolor='#fcfcfb', lw=1.5)
        ax.scatter([r.local_pct], [y], s=55, facecolor='none', edgecolor=L, lw=2, zorder=3)
        ax.text(12.6, y, f"{100*r.share_bridge_lower:.0f}%", va='center', ha='right', fontsize=8, color=MUTED)
        if pn == 'all':
            ax.text(-0.3, y, lab, va='center', ha='right', fontsize=8.5, color=INK, transform=ax.get_yaxis_transform() if False else ax.transData)
    ax.set_xlim(0, 13); ax.set_title(title, fontsize=10, color=INK, loc='left')
    ax.set_xlabel('inter-scanner median |a − 1| (%)', fontsize=9, color=MUTED)
    ax.text(12.6, 0.8, 'bridge\nlower', ha='right', fontsize=7.5, color=MUTED)
    ax.set_yticks([]); ax.grid(axis='x', color='#e6e5e1', lw=0.8); ax.set_axisbelow(True)
    for sp_ in ['top', 'right', 'left']: ax.spines[sp_].set_visible(False)
    ax.tick_params(colors=MUTED, labelsize=8)
axes[0].scatter([], [], color=B, label='bridge'); axes[0].scatter([], [], facecolor='none', edgecolor=L, lw=2, label='local')
fig.legend(loc='upper center', ncol=2, frameon=False, fontsize=9, bbox_to_anchor=(0.62, 0.995))
fig.suptitle('Bridge vs local on the same inter-scanner pairs (different locals, D8): leave one subject out', fontsize=10, x=0.02, ha='left', y=0.955, color=INK)
fig.subplots_adjust(left=0.27, right=0.98, top=0.85, bottom=0.1, wspace=0.08)
fig.savefig(out, dpi=150)
