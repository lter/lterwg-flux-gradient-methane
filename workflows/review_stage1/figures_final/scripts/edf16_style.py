import sys; sys.path.insert(0,'/home/claude/figstyle')
import figstyle as S; S.apply()
import pandas as pd,numpy as np,rasterio,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
g=pd.read_csv('global_points_terms_wad2m_adj.csv')
sites=pd.read_csv('/home/claude/site/site_classes.csv'); sites=sites[~sites.SITE_ID.isin(['KONA','US-JRn'])]
with rasterio.open('/home/claude/wc/wc2.1_10m_bio_1.tif') as r: land=np.isfinite(np.where(r.read(1)==r.nodata,np.nan,r.read(1)))
fig,ax=plt.subplots(figsize=(S.W,4.2)); fig.subplots_adjust(left=0.01,right=0.99,top=0.93,bottom=0.16)
ax.imshow(np.where(land,1,np.nan),extent=[-180,180,-90,90],cmap=LinearSegmentedColormap.from_list('l',['#e9e8e4','#e9e8e4']),interpolation='nearest')
ax.set_xlim(-180,180); ax.set_ylim(-58,80); ax.set_xticks([]); ax.set_yticks([])
for y in [-23.5,23.5]: ax.axhline(y,color='#bdbcb7',lw=0.5,ls=(0,(3,3)))
for s in ax.spines.values(): s.set_visible(False)
hi=g.reach>0.5
ax.scatter(g.lon[~hi],g.lat[~hi],s=2.5,color='#d3d2cd',lw=0,zorder=2,label='roots above water table')
ax.scatter(g.lon[hi],g.lat[hi],s=5,color=S.VEG,lw=0,zorder=3,label='roots reach water table')
m=pd.read_pickle('/home/claude/enh_memo/monthly.pkl').groupby('SITE_ID').agg(reach=('reach','first')).join(sites.set_index('SITE_ID')[['lat','lon']])
ax.scatter(m.lon,m.lat,s=14,marker='^',facecolor=S.INK,edgecolor='white',lw=0.5,zorder=5,label='towers')
mh=m[m.reach>0.5]; ax.scatter(mh.lon,mh.lat,s=55,marker='o',facecolor='none',edgecolor=S.INK,lw=1.1,zorder=6,label=f'towers where roots reach ({len(mh)})')
S.title(ax,'','Where roots reach the water table')
S.callout(ax,0.015,0.04,f"Roots reach the water table on\n{hi.mean()*100:.0f}% of uplands; {(g.lat[hi].abs()<23.5).mean()*100:.0f}% of that is tropical",va='bottom')
ax.legend(loc='upper center',bbox_to_anchor=(0.5,0.0),ncol=4,frameon=False,markerscale=1.6,handletextpad=0.3,columnspacing=1.0)
fig.savefig('edf16_root_reach.png',bbox_inches='tight',pad_inches=0.05); print('ok')
