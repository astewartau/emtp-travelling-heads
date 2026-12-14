import pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
t=pd.read_pickle('tr_is.pkl')
x=t.bridge_inter_scanner*100; y=t.local_inter_scanner*100
bsel=t.bridge_inter_scanner<=t.bridge_inter_scanner.quantile(.25); csel=t.top10; both=bsel&csel
BG='#F7F7F4'; INK='#1F2933'; SUB='#4A5568'
fig,ax=plt.subplots(figsize=(9,7.2),facecolor=BG)
ax.axvspan(1,x[bsel].max(),color='#E8EEF5',zorder=0)
ax.text(1.55,70,'Best 25% on bridge',color='#2F5D8A',fontsize=12,va='top')
rest=~bsel&~csel
ax.scatter(x[rest],y[rest],s=11,c='#B8BEC4',lw=0,label='Other pipelines')
ax.scatter(x[bsel&~csel],y[bsel&~csel],s=18,c='#7FA6CC',lw=0,label='Best 25% on bridge')
ax.scatter(x[csel&~bsel],y[csel&~bsel],s=26,facecolors='none',edgecolors='#2F5D8A',lw=1.2,label='Challenge 2.0 top 10%')
ax.scatter(x[both],y[both],s=30,c='#2F5D8A',lw=0,label='Both')
ax.plot([1,80],[1,80],ls='--',c='#9AA5B1',lw=1); ax.text(28,22,'y = x',color=SUB,fontsize=11)
rows=[('All pipelines',slice(None),616),('Best 25% on bridge',bsel,bsel.sum()),('Challenge 2.0 top 10%',csel,csel.sum()),('Both',both,both.sum())]
ax.text(0.98,0.30,'Local inter-scanner |a−1|, median',transform=ax.transAxes,ha='right',fontsize=11.5,color=INK,weight='bold')
for i,(lab,s,n) in enumerate(rows):
    ax.text(0.98,0.24-i*0.055,f'{lab} (n={n}): {y[s].median():.1f}%',transform=ax.transAxes,ha='right',fontsize=11.5,color=SUB)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1.5,80); ax.set_ylim(1.5,80)
tk=[2,5,10,20,50]; ax.set_xticks(tk); ax.set_xticklabels([f'{v}%' for v in tk]); ax.set_yticks(tk); ax.set_yticklabels([f'{v}%' for v in tk]); ax.minorticks_off()
ax.set_xlabel('Bridge protocol: inter-scanner |a−1|',fontsize=13,color=INK); ax.set_ylabel('Local protocols: inter-scanner |a−1|',fontsize=13,color=INK)
ax.set_title('Inter-scanner agreement per pipeline: bridge vs local protocols',fontsize=14,color=INK,loc='left')
ax.set_facecolor(BG); ax.grid(True,color='#E1E4E8',lw=.8); [s.set_visible(False) for s in ax.spines.values()]; ax.tick_params(colors=SUB,labelsize=11)
ax.legend(loc='upper left',bbox_to_anchor=(0,0.93),frameon=False,fontsize=11)
fig.tight_layout(); fig.savefig('bridge_select_local.png',dpi=150,facecolor=BG)
