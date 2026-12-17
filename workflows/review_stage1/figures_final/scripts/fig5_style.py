import sys; sys.path.insert(0,'/home/claude/figstyle')
import figstyle as S; S.apply()
import pandas as pd,numpy as np,rasterio,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,PowerNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
def seq(c): return LinearSegmentedColormap.from_list('s',['#eef3f1',c,'#0f1f1a' if c==S.WET else '#1d3a0c'],N=256)
wetcm=LinearSegmentedColormap.from_list('w',['#d9eff0','#5fb6bd',S.WET,'#0b4a50'])
vegcm=LinearSegmentedColormap.from_list('v',['#e3f0d6','#97c66b',S.VEG,'#28530f'])
g=pd.read_csv('global_points_terms_wad2m_adj.csv')
sites=pd.read_csv('/home/claude/site/site_classes.csv'); sites=sites[~sites.SITE_ID.isin(['KONA','US-JRn'])]
with rasterio.open('/home/claude/wc/wc2.1_10m_bio_1.tif') as r: land=np.isfinite(np.where(r.read(1)==r.nodata,np.nan,r.read(1)))
T=pd.read_csv('global_terms_wad2m_adj.csv').set_index('subset')
fig=plt.figure(figsize=(S.W,8.9))
gs=fig.add_gridspec(3,2,height_ratios=[1,1,0.72],width_ratios=[1,0.025],hspace=0.22,wspace=0.02,left=0.02,right=0.93,top=0.97,bottom=0.06)
def base(ax):
    ax.imshow(np.where(land,1,np.nan),extent=[-180,180,-90,90],cmap=LinearSegmentedColormap.from_list('l',['#e9e8e4','#e9e8e4']),interpolation='nearest')
    ax.set_xlim(-180,180); ax.set_ylim(-58,80); ax.set_xticks([]); ax.set_yticks([])
    for y in [-23.5,23.5]: ax.axhline(y,color='#bdbcb7',lw=0.5,ls=(0,(3,3)))
    for s in ax.spines.values(): s.set_visible(False)
for row,(col,cm,lt,txt) in enumerate([('W',wetcm,'a   Wet-area hot spots',f"+{T.loc['All uplands','wetland_Tg']:.0f} Tg CH₄ yr⁻¹ ({T.loc['All uplands','wetland_lo']:.0f}–{T.loc['All uplands','wetland_hi']:.0f})\nhalf from 2% of uplands"),
                                      ('V',vegcm,'b   Vegetation-associated enhancement',f"+{T.loc['All uplands','veg_Tg']:.0f} Tg CH₄ yr⁻¹ ({T.loc['All uplands','veg_lo']:.0f}–{T.loc['All uplands','veg_hi']:.0f})\n{T.loc['Tropics','veg_Tg']:.0f} Tg in the tropics")]):
    ax=fig.add_subplot(gs[row,0]); cax=fig.add_subplot(gs[row,1]); base(ax)
    d=g.sort_values(col); z=d[col]>0.05
    ax.scatter(d.lon[~z],d.lat[~z],s=2,color='#d3d2cd',lw=0,zorder=2)
    sc=ax.scatter(d.lon[z],d.lat[z],c=d[col][z],cmap=cm,norm=PowerNorm(0.5,0,10),s=4.5,lw=0,zorder=3)
    ax.scatter(sites.lon,sites.lat,s=14,marker='^',facecolor=S.INK,edgecolor='white',lw=0.5,zorder=5)
    cb=fig.colorbar(sc,cax=cax,extend='max'); cb.set_label('mg C m⁻² d⁻¹'); cb.outline.set_visible(False)
    S.title(ax,lt[0],lt[4:]); S.callout(ax,0.015,0.04,txt,va='bottom')
    if row==0: ax.legend(handles=[Line2D([],[],ls='',marker='^',mfc=S.INK,mec='white',ms=6,label='towers (71)')],loc='upper right',bbox_to_anchor=(1,1.13),frameon=False)
ax=fig.add_subplot(gs[2,0])
c=pd.read_csv('/home/claude/rem/continent_ecosystem_aoa.csv'); A=c.groupby('aoa')[['soil','hotspots','veg','net']].sum()
terms=[('soil','Soil sink (MeMo)',S.SOIL,(-43.3,-28.7)),('hotspots','Wet-area hot spots',S.WET,(6.5,25.9)),
       ('veg','Vegetation-associated',S.VEG,(30.2,116)),('net','Net',S.NET,(4,103))]
for i,(k,lab,col,ci) in enumerate(terms):
    y=len(terms)-1-i; ins,out=A.loc['inside',k],A.loc['outside',k]; tot=ins+out
    ax.barh(y,ins,color=col,height=0.62,edgecolor='white',lw=0.6)
    ax.barh(y,out,left=ins,color=col,alpha=0.45,hatch='////',height=0.62,edgecolor='white',lw=0.6)
    ax.errorbar(tot,y,xerr=[[tot-ci[0]],[ci[1]-tot]],fmt='o',color=S.INK,ms=3.5,capsize=3,lw=1,zorder=5)
    f=lambda v:str(v).replace('-','−')
    ax.text(124,y,f"{'+' if tot>0 else ''}{f(round(tot,1))} ({f(ci[0])} to {f(ci[1])})",va='center',ha='left')
ax.axvline(0,color='#8a8a86',lw=0.7)
ax.set_yticks(range(4)); ax.set_yticklabels([t[1] for t in terms][::-1])
ax.set_xlim(-55,185); ax.set_xticks([-50,0,50,100]); ax.set_xticklabels(['−50','0','50','100']); ax.set_xlabel('Tg CH₄ yr⁻¹')
S.title(ax,'c','Global upland terms')
ax.legend([Patch(facecolor='#8a8a86'),Patch(facecolor='#8a8a86',alpha=0.45,hatch='////',edgecolor='white')],['inside AOA','outside AOA'],frameon=False,loc='upper left',bbox_to_anchor=(0.33,1.02))
pos=ax.get_position(); ax.set_position([0.25,pos.y0,0.7,pos.height])
fig.savefig('fig5_upland_terms.png'); print('ok')
