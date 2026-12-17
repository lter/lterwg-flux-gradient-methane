import sys; sys.path.insert(0,'/home/claude/figstyle')
import figstyle as S; S.apply()
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
INK='#1f1f1e'; MUTED='#6b6b68'
seq=LinearSegmentedColormap.from_list('s',['#f6f5f2','#c9c7c0','#8a8882','#4a4945','#1f1f1e'])
d=pd.read_csv('matrix_site_data.csv')
d=d.rename(columns={'delta_SMUD':'departure_MeMo'})  # historical column name: it holds tower flux minus MeMo, not SMUD
top=d.sort_values('departure_MeMo',ascending=False).head(20)
cols=[('IDX_Wet','Wet\nindex'),('IDX_Plant','Veg.\nindex'),('IDX_Transport','Trans.\nindex'),
      ('herb_wetland_1000m','Wetland\n< 1 km'),('frac_months_rz_above_fc','Root zone\n> field\ncapacity'),('GPP_gC','GPP'),('rho_VPD_within_day','CH₄–VPD\ncoupling'),('rel_leafon','Leaf-on\nCH₄\nexcess')]
P=np.column_stack([top[c].values if c.startswith('IDX') else d[c].rank(pct=True).reindex(top.index).values for c,_ in cols])
fig,ax=plt.subplots(figsize=(S.W,7.6)); fig.subplots_adjust(left=0.34,right=0.99,top=0.86,bottom=0.12)
ax.imshow(np.ma.masked_invalid(P),cmap=seq,vmin=0,vmax=1,aspect='auto')
for i in range(P.shape[0]):
    for j in range(P.shape[1]):
        v=P[i,j]; ax.text(j,i,'–' if np.isnan(v) else f'{v:.2f}',ha='center',va='center',fontsize=S.FS,color='white' if (not np.isnan(v) and v>0.55) else INK)
ax.axvline(2.5,color='white',lw=5)
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[1] for c in cols],fontsize=S.FS-0.5)
ax.xaxis.tick_top(); ax.tick_params(length=0)
for tl,colr in zip(ax.get_xticklabels(),[S.WET,S.VEG,'#6b6b68']+[S.INK]*5): tl.set_color(colr); tl.set_fontweight('bold' if colr!=S.INK else 'normal')
eco={'Grassland':'grassland','Shrubland':'shrubland','Forest':'forest'}
lab=[f"{r.SITE_ID} ({r.method}, {eco.get(r.EcoType,r.EcoType)})  +{r.departure_MeMo:.1f}" for r in top.itertuples()]
ax.set_yticks(range(len(top))); ax.set_yticklabels(lab,fontsize=S.FS)
for sp in ax.spines.values(): sp.set_visible(False)
cb=fig.add_axes([0.45,0.05,0.45,0.015]); c=fig.colorbar(plt.cm.ScalarMappable(cmap=seq,norm=plt.Normalize(0,1)),cax=cb,orientation='horizontal')
c.set_label('Percentile across the 71 upland sites'); c.outline.set_visible(False)
fig.savefig('edf_top20_departures.png',bbox_inches='tight'); print('ok')
