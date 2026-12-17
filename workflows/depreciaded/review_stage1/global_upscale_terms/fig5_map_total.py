import pandas as pd,numpy as np,rasterio,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,PowerNorm
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9})
INK='#1f1f1e'; MUTED='#6b6b68'
blue=LinearSegmentedColormap.from_list('b',['#cde2fb','#6da7ec','#256abf','#0d366b'])
orng=LinearSegmentedColormap.from_list('o',['#fbe0d3','#f2a07f','#eb6834','#8f3410'])
g=pd.read_csv('global_points_terms_wad2m_adj.csv')
sites=pd.read_csv('/home/claude/site/site_classes.csv'); sites=sites[~sites.SITE_ID.isin(['KONA','US-JRn'])]
with rasterio.open('/home/claude/wc/wc2.1_10m_bio_1.tif') as r: land=np.isfinite(np.where(r.read(1)==r.nodata,np.nan,r.read(1)))
T=pd.read_csv('global_terms_wad2m_adj.csv').set_index('subset')
fig,axs=plt.subplots(3,1,figsize=(11,15.5))
def base(ax):
    ax.imshow(np.where(land,1,np.nan),extent=[-180,180,-90,90],cmap=LinearSegmentedColormap.from_list('l',['#e9e8e4','#e9e8e4']),interpolation='nearest')
    ax.set_xlim(-180,180); ax.set_ylim(-58,78); ax.set_xticks([]); ax.set_yticks([])
    for y in [-23.5,23.5]: ax.axhline(y,color='#bdbcb7',lw=0.6,ls=(0,(3,3)))
    for s in ax.spines.values(): s.set_visible(False)
def towers(ax,lab=True):
    ax.scatter(sites.lon,sites.lat,s=26,marker='^',facecolor=INK,edgecolor='white',lw=0.8,zorder=5,label=f'Tower sites ({len(sites)})' if lab else None)
for ax,col,cm,vmax,ttl,tot in [(axs[0],'W',blue,10,'A  Wet-area hot spots (beyond WAD2M wetlands)',f"+{T.loc['All uplands','wetland_Tg']:.0f} Tg CH4 yr⁻¹ ({T.loc['All uplands','wetland_lo']:.0f}–{T.loc['All uplands','wetland_hi']:.0f}); after removing WAD2M wetland area; half from the 2% of uplands with >20% wet cover beyond WAD2M"),
                               (axs[1],'V',orng,10,'B  Vegetation-associated enhancement',f"+{T.loc['All uplands','veg_Tg']:.0f} Tg CH4 yr⁻¹ ({T.loc['All uplands','veg_lo']:.0f}–{T.loc['All uplands','veg_hi']:.0f}); {T.loc['Tropics','veg_Tg']:.0f} Tg in the tropics; WAD2M wetland area removed")]:
    base(ax); d=g.sort_values(col); z=d[col]>0.05
    ax.scatter(d.lon[~z],d.lat[~z],s=4,color='#d3d2cd',lw=0,zorder=2)
    sc=ax.scatter(d.lon[z],d.lat[z],c=d[col][z],cmap=cm,norm=PowerNorm(0.5,0,vmax),s=9,lw=0,zorder=3)
    towers(ax)
    cb=fig.colorbar(sc,ax=ax,fraction=0.025,pad=0.01,extend='max'); cb.set_label('mg C m⁻² d⁻¹ (annual mean)',color=MUTED); cb.outline.set_visible(False)
    ax.set_title(ttl,loc='left',fontsize=12,color=INK,fontweight='bold',pad=20); ax.text(0,1.005,tot,transform=ax.transAxes,fontsize=9,color=MUTED,va='bottom')
    ax.legend(loc='lower left',frameon=False,fontsize=8.5)
ax=axs[2]; base(ax); hi=g.reach>0.5
ax.scatter(g.lon[~hi],g.lat[~hi],s=4,color='#d3d2cd',lw=0,zorder=2,label='Roots above the water table')
ax.scatter(g.lon[hi],g.lat[hi],s=9,color='#eb6834',lw=0,zorder=3,label=f'Roots reach the water table (reach > 0.5): {hi.mean()*100:.0f}% of upland area')
m=pd.read_pickle('/home/claude/enh_memo/monthly.pkl').groupby('SITE_ID').agg(reach=('reach','first')).join(sites.set_index('SITE_ID')[['lat','lon']])
ax.scatter(m.lon,m.lat,s=26,marker='^',facecolor=INK,edgecolor='white',lw=0.8,zorder=5,label='Tower sites')
mh=m[m.reach>0.5]; ax.scatter(mh.lon,mh.lat,s=90,marker='o',facecolor='none',edgecolor=INK,lw=1.4,zorder=6,label=f'Towers with reach > 0.5 ({len(mh)})')
ax.set_title('C  Where the vegetation-associated term is extrapolated',loc='left',fontsize=12,color=INK,fontweight='bold',pad=20)
ax.text(0,1.005,f"{(g.lat[hi].abs()<23.5).mean()*100:.0f}% of root-reach uplands are tropical; no tropical tower constrains the coefficient",transform=ax.transAxes,fontsize=9,color=MUTED,va='bottom')
ax.legend(loc='lower left',frameon=False,fontsize=8.5)
fig.text(0.01,0.005,'Points: 4,537 area-weighted upland samples (WorldCover forest, grassland, shrubland, tundra; no cropland).\nTotals exclude each grid cell’s WAD2M wetland fraction (2000–2020 annual mean); colours show flux per m² of upland. Dashed lines: Tropics of Cancer and Capricorn.',fontsize=8,color=MUTED)
fig.tight_layout(); fig.savefig('upland_enhancement_maps_wad2m.png',dpi=170,bbox_inches='tight',facecolor='white')
