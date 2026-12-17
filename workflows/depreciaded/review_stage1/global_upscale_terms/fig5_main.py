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
fig=plt.figure(figsize=(11,15.5)); gsp=fig.add_gridspec(3,1,height_ratios=[1,1,0.62],hspace=0.28); axs=[fig.add_subplot(gsp[i]) for i in range(3)]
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

ax=axs[2]
c=pd.read_csv('/home/claude/rem/continent_ecosystem_aoa.csv'); A=c.groupby('aoa')[['soil','hotspots','veg','net']].sum()
terms=[('soil','Soil sink (MeMo)','#6b7f99',(-43.3,-28.7)),('hotspots','Wet-area hot spots','#256abf',(6.5,25.9)),
       ('veg','Vegetation-associated','#eb6834',(30.2,116)),('net','Net','#3a3a38',(4,103))]
for i,(k,lab,col,ci) in enumerate(terms):
    y=len(terms)-1-i; ins,out=A.loc['inside',k],A.loc['outside',k]
    ax.barh(y,ins,color=col,height=0.6,edgecolor='white',lw=0.8)
    ax.barh(y,out,left=ins,color=col,alpha=0.45,hatch='////',height=0.6,edgecolor='white',lw=0.8)
    tot=ins+out; ax.errorbar(tot,y,xerr=[[tot-ci[0]],[ci[1]-tot]],fmt='o',color=INK,ms=4,capsize=4,lw=1.1,zorder=5)
    fm=lambda v:(f"{v:+.1f}" if isinstance(v,float) and v!=int(v) else f"{v:+g}").replace('-','−')
    ax.text(128,y,f"{fm(round(tot,1))}  ({str(ci[0]).replace('-','−')} to {str(ci[1]).replace('-','−')})",va='center',ha='left',fontsize=9.5,color=INK)
ax.axvline(0,color=MUTED,lw=0.8)
ax.set_yticks(range(len(terms))); ax.set_yticklabels([t[1] for t in terms][::-1],fontsize=10.5,color=INK)
ax.set_xlim(-60,175); ax.set_xticks([-50,-25,0,25,50,75,100,125]); ax.set_xticklabels([str(v).replace('-','−') for v in [-50,-25,0,25,50,75,100,125]]); ax.set_xlabel('Tg CH₄ yr⁻¹ (non-cropland uplands, 92.6 million km², WAD2M wetland area removed)',color=INK)
for s in ['top','right']: ax.spines[s].set_visible(False)
from matplotlib.patches import Patch
ax.legend([Patch(facecolor='#8a8a86'),Patch(facecolor='#8a8a86',alpha=0.45,hatch='////',edgecolor='white')],['Inside the area of applicability','Outside the area of applicability'],frameon=False,loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2,fontsize=9)
ax.text(0,1.02,'Points and whiskers: global total and 95% interval; values at right as in Table 1',transform=ax.transAxes,fontsize=9,color=MUTED,va='bottom')
ax.set_title('C  Global upland CH₄ terms',loc='left',fontsize=12,color=INK,fontweight='bold',pad=20)
fig.text(0.01,0.005,'Points in A and B: 4,537 area-weighted upland samples (WorldCover forest, grassland, shrubland, tundra; no cropland). Totals exclude each grid cell’s WAD2M wetland fraction (2000–2020 annual mean);\ncolours show flux per m² of upland. Dashed lines: Tropics of Cancer and Capricorn.',fontsize=8,color=MUTED)
fig.savefig('fig5_upland_terms.png',dpi=170,bbox_inches='tight',facecolor='white')
