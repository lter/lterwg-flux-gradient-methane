import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,'axes.edgecolor':'#bbbbbb'})
INK='#1f1f1e'; MUTED='#6b6b68'
div=LinearSegmentedColormap.from_list('d',['#184f95','#5598e7','#f0efec','#ec7a79','#b8302f'])
seq=LinearSegmentedColormap.from_list('s',['#f3f7fd','#9ec5f4','#3987e5','#184f95','#0d366b'])
R=pd.read_csv('matrix_rho.csv'); R['group']=R.group.replace({'Plant activity':'Vegetation-associated\n(plant activity)'}); d=pd.read_csv('matrix_site_data.csv')
d=d.rename(columns={'delta_SMUD':'departure_MeMo'})  # historical column name: it holds tower flux minus MeMo, not SMUD
subs=['All sites','Weak sites','Strong-source sites','Gradient (GF)','Eddy cov. (EC)']
fig=plt.figure(figsize=(15.5,8.8)); gs=fig.add_gridspec(1,2,width_ratios=[1.05,1],wspace=0.55)
# ---- A
ax=fig.add_subplot(gs[0]); M=R[subs].values
ax.imshow(M,cmap=div,vmin=-0.6,vmax=0.6,aspect='auto')
for i in range(M.shape[0]):
    for j,s in enumerate(subs):
        v=M[i,j]; p=R.loc[i,s+'_p']
        if np.isnan(v): continue
        star='**' if p<0.01 else '*' if p<0.05 else ''
        ax.text(j,i,f'{v:+.2f}{star}',ha='center',va='center',fontsize=7.5,color='white' if abs(v)>0.38 else INK,fontweight='bold' if p<0.05 else 'normal')
ax.set_xticks(range(len(subs))); ax.set_xticklabels([s.replace(' sites','\nsites').replace(' (','\n(') for s in subs],color=INK)
ax.xaxis.tick_top(); ax.set_yticks(range(len(R))); ax.set_yticklabels(R.label,color=INK)
ns=[f"n={int(R[s+'_n'].max())}" for s in subs]
for j,n in enumerate(ns): ax.text(j,len(R)-0.35,n,ha='center',va='top',fontsize=7,color=MUTED)
prev=None
for i,g in enumerate(R.group):
    if g!=prev:
        if i>0: ax.axhline(i-0.5,color='white',lw=3)
        n=(R.group==g).sum(); ax.text(-0.62-0.0,i-0.5+n/2,'',)
        ax.annotate(g,xy=(-0.04,1-(i+n/2)/len(R)),xycoords='axes fraction',xytext=(-180,0),textcoords='offset points',ha='right',va='center',fontsize=8.5,fontweight='bold',color=INK,rotation=0)
        prev=g
for sp in ax.spines.values(): sp.set_visible(False)
ax.set_title('A  Spearman ρ with departure from the MeMo soil sink\n(tower total CH₄ flux − MeMo soil sink; * p<0.05, ** p<0.01)',loc='left',fontsize=10,color=INK,pad=38)
# ---- B
ax2=fig.add_subplot(gs[1])
top=d.sort_values('departure_MeMo',ascending=False).head(20)
cols=[('IDX_Wet','Wet\nareas\nindex'),('IDX_Plant','Veg.-\nassociated\nindex'),('IDX_Transport','Transport\nsignature\nindex'),
      ('herb_wetland_1000m','Wetland\n<1 km'),('frac_months_rz_above_fc','Root\nzone\n> FC'),('GPP_gC','GPP'),('rho_VPD_within_day','CH4–\nVPD\ncoupling'),('rel_leafon','Leaf-on\nCH4\nexcess')]
P=np.column_stack([top[c].values if c.startswith('IDX') else d[c].rank(pct=True).reindex(top.index).values for c,_ in cols])
ax2.imshow(np.ma.masked_invalid(P),cmap=seq,vmin=0,vmax=1,aspect='auto')
for i in range(P.shape[0]):
    for j in range(P.shape[1]):
        v=P[i,j]; ax2.text(j,i,'–' if np.isnan(v) else f'{v:.2f}',ha='center',va='center',fontsize=7,color='white' if (not np.isnan(v) and v>0.6) else INK)
ax2.axvline(2.5,color='white',lw=4)
ax2.set_xticks(range(len(cols))); ax2.set_xticklabels([c[1] for c in cols],color=INK,fontsize=7.5); ax2.xaxis.tick_top()
lab=[f"{r.SITE_ID} ({r.method}, { {'Grassland':'grassland','Shrubland':'shrubland','Forest':'forest'}.get(r.EcoType,r.EcoType)})  +{r.departure_MeMo:.1f}" for r in top.itertuples()]
ax2.set_yticks(range(len(top))); ax2.set_yticklabels(lab,color=INK,fontsize=7.8)
for sp in ax2.spines.values(): sp.set_visible(False)
ax2.set_title('B  20 largest departures from the soil sink (mg C m⁻² d⁻¹)\nindex = mean percentile of its group; other columns = site percentile',loc='left',fontsize=10,color=INK,pad=38)
cb=fig.add_axes([0.08,0.04,0.25,0.015]); fig.colorbar(plt.cm.ScalarMappable(cmap=div,norm=plt.Normalize(-0.6,0.6)),cax=cb,orientation='horizontal').set_label('ρ (A)',color=MUTED)
cb2=fig.add_axes([0.62,0.04,0.25,0.015]); fig.colorbar(plt.cm.ScalarMappable(cmap=seq,norm=plt.Normalize(0,1)),cax=cb2,orientation='horizontal').set_label('Percentile across 71 sites (B)',color=MUTED)
fig.savefig('soilsink_departure_matrix.png',dpi=200,bbox_inches='tight',facecolor='white')
