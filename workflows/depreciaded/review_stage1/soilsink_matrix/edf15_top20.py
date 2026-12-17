import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.edgecolor':'#bbbbbb'})
INK='#1f1f1e'; MUTED='#6b6b68'
seq=LinearSegmentedColormap.from_list('s',['#f3f7fd','#9ec5f4','#3987e5','#184f95','#0d366b'])
d=pd.read_csv('matrix_site_data.csv')
top=d.sort_values('delta_SMUD',ascending=False).head(20)
cols=[('IDX_Wet','Wet-area\nindex'),('IDX_Plant','Vegetation-\nassociated\nindex'),('IDX_Transport','Transport-\nsignature\nindex'),
      ('herb_wetland_1000m','Wetland\n< 1 km'),('frac_months_rz_above_fc','Root zone\n> field\ncapacity'),('GPP_gC','GPP'),('rho_VPD_within_day','CH₄–VPD\ncoupling'),('rel_leafon','Leaf-on\nCH₄\nexcess')]
P=np.column_stack([top[c].values if c.startswith('IDX') else d[c].rank(pct=True).reindex(top.index).values for c,_ in cols])
fig,ax=plt.subplots(figsize=(10,9.5))
ax.imshow(np.ma.masked_invalid(P),cmap=seq,vmin=0,vmax=1,aspect='auto')
for i in range(P.shape[0]):
    for j in range(P.shape[1]):
        v=P[i,j]; ax.text(j,i,'–' if np.isnan(v) else f'{v:.2f}',ha='center',va='center',fontsize=10,color='white' if (not np.isnan(v) and v>0.6) else INK)
ax.axvline(2.5,color='white',lw=5)
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[1] for c in cols],color=INK,fontsize=10); ax.xaxis.tick_top(); ax.tick_params(length=0)
eco={'Grassland':'grassland','Shrubland':'shrubland','Forest':'forest'}
lab=[f"{r.SITE_ID} ({r.method}, {eco.get(r.EcoType,r.EcoType)})   +{r.delta_SMUD:.1f}" for r in top.itertuples()]
ax.set_yticks(range(len(top))); ax.set_yticklabels(lab,color=INK,fontsize=10.5)
for sp in ax.spines.values(): sp.set_visible(False)
cb=fig.add_axes([0.35,0.04,0.45,0.013]); c=fig.colorbar(plt.cm.ScalarMappable(cmap=seq,norm=plt.Normalize(0,1)),cax=cb,orientation='horizontal')
c.set_label('Percentile across the 71 upland sites',color=INK,fontsize=10); c.ax.tick_params(labelsize=9)
fig.savefig('edf_top20_departures.png',dpi=300,bbox_inches='tight',facecolor='white'); print('ok')
