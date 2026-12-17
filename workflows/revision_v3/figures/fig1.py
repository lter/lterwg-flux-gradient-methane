"""
figures/fig1.py -- Fig. 1 (upland sites switch between source and sink days). Ported from
workflows/depreciaded/2026-12-17/workflows/review_stage1/figures_final/scripts/fig1_style.py; reads OUT/figdata/ from fig_data.py. Writes OUT/figures/fig1_switching.png.
"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
OUT = os.environ.get('OUT', 'revision_v3'); D = os.path.join(OUT, 'figdata'); FIG = os.path.join(OUT, 'figures'); os.makedirs(FIG, exist_ok=True)
import figstyle as S; S.apply()
import pandas as pd,numpy as np,matplotlib,matplotlib.ticker
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
CL=S.CL; COL=S.CLASS
MK={'Forest':'o','Grassland':'s','Shrubland':'^'}
g=pd.read_csv(f'{D}/site_daystats.csv',index_col=0)
for c in ['mS','mK','dmean']: g[c]*=48
d=pd.read_csv(f'{D}/days.csv.gz'); d=d[d.flux.notna() & d.SITE_ID.isin(g.index)].copy()
d['f']=d.flux*48; d['dc']=np.digitize(d.f,[-1,0,5],right=True); d['day']=pd.to_datetime(d.day)
N=120; order=[]
for c in CL: order+=list(g[g.cls==c].sort_values('p').index)
M=np.full((len(order),N),np.nan)
for i,s in enumerate(order):
    x=d[d.SITE_ID==s].sort_values('day'); yr=x.day.dt.year.value_counts().idxmax(); x=x[x.day.dt.year>=yr].head(N); M[i,:len(x)]=x.dc.values
fig=plt.figure(figsize=(S.W,8.2))
gs=fig.add_gridspec(3,2,height_ratios=[1.25,1,1],hspace=0.62,wspace=0.32,left=0.15,right=0.98,top=0.965,bottom=0.1)
ax=fig.add_subplot(gs[0,:]); _p=ax.get_position(); ax.set_position([0.19,_p.y0,0.98-0.19,_p.height])
cm=ListedColormap([COL[c] for c in CL]); cm.set_bad('#f2f2f0')
ax.imshow(np.ma.masked_invalid(M),aspect='auto',cmap=cm,norm=BoundaryNorm([-.5,.5,1.5,2.5,3.5],4),interpolation='nearest')
y0=0
for c in CL:
    n=(g.cls==c).sum()
    ax.plot([-3,-3],[y0-0.4,y0+n-0.6],color=COL[c],lw=5,solid_capstyle='butt',clip_on=False)
    ax.text(-5,y0+n/2-0.5,(f'{c}\n({n})' if n>12 else f'{c} ({n})'),ha='right',va='center',fontsize=S.FS-0.5)
    if y0: ax.axhline(y0-0.5,color='white',lw=1.2)
    y0+=n
ax.set_yticks([]); ax.set_xlim(-0.5,N-0.5); ax.set_xlabel('Observed day',loc='left')
for s in ['left','bottom']: ax.spines[s].set_visible(False)
S.title(ax,'a','Day class at each site')
ax.legend([Patch(color=COL[c]) for c in CL],[c+' day' for c in CL],ncol=4,frameon=False,loc='upper right',bbox_to_anchor=(1,-0.12),handlelength=1,columnspacing=0.9)
# b
b=fig.add_subplot(gs[1,0])
for c in CL:
    for e,m in MK.items():
        x=g[(g.cls==c)&(g.EcoType==e)]; b.scatter(x.p,x.flux,c=COL[c],marker=m,s=22,edgecolor='white',lw=0.5,zorder=3)
b.set_yscale('symlog',linthresh=1); b.axhline(0,color='#999',lw=0.6); b.axvline(0.5,color='#999',lw=0.6,ls='--')
b.set_yticks([-10,-1,0,1,10,100]); b.set_yticklabels(['−10','−1','0','1','10','100'])
b.set_xlabel('Share of source days'); b.set_ylabel('Site flux (mg C m⁻² d⁻¹)')
S.title(b,'b','Source-day share sets sign')
S.callout(b,0.03,0.97,'AUC 0.95, source vs sink sites')
# c
c_=fig.add_subplot(gs[1,1]); rng=np.random.default_rng(0)
for i,c in enumerate(CL):
    x=g[g.cls==c]
    for e,m in MK.items():
        xx=x[x.EcoType==e]
        c_.scatter(i-0.17+rng.uniform(-.1,.1,len(xx)),xx.mS,c=S.SOURCE,marker=m,s=16,edgecolor='white',lw=0.4,zorder=3)
        c_.scatter(i+0.17+rng.uniform(-.1,.1,len(xx)),xx.mK.abs(),facecolor='white',edgecolor=S.SINK,marker=m,s=16,lw=0.8,zorder=3)
    c_.plot([i-.32,i-.02],[x.mS.median()]*2,color=S.INK,lw=1.4); c_.plot([i+.02,i+.32],[x.mK.abs().median()]*2,color=S.INK,lw=1.4)
c_.set_yscale('log'); c_.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p:f'{v:g}')); c_.set_xticks(range(4)); c_.set_xticklabels(['strong\nsink','weak\nsink','weak\nsource','strong\nsource'])
c_.set_ylabel('Day flux size (mg C m⁻² d⁻¹)'); S.title(c_,'c','Day flux size sets strength')
S.callout(c_,0.03,0.97,'AUC 0.86, strong vs weak sites')
# d
dd=fig.add_subplot(gs[2,0]); E=['Forest','Grassland','Shrubland']
ct=pd.crosstab(g.EcoType,g.cls)[CL].loc[E]; sh=ct.div(ct.sum(axis=1),axis=0); left=np.zeros(3)
for c in CL: dd.barh(range(3),sh[c],left=left,color=COL[c],edgecolor='white',lw=0.6,height=0.65); left+=sh[c].values
dd.set_yticks(range(3)); dd.set_yticklabels([f'{e} ({ct.loc[e].sum()})' for e in E]); dd.invert_yaxis()
dd.set_xlabel('Share of sites'); dd.set_xlim(0,1); S.title(dd,'d','Site classes by ecosystem')
# e
ee=fig.add_subplot(gs[2,1])
for i,e in enumerate(E):
    x=g[g.EcoType==e]
    ee.scatter(i-0.17+rng.uniform(-.1,.1,len(x)),x.mS,c=S.SOURCE,s=14,marker=MK[e],edgecolor='white',lw=0.4)
    ee.scatter(i+0.17+rng.uniform(-.1,.1,len(x)),x.mK.abs(),facecolor='white',edgecolor=S.SINK,s=14,marker=MK[e],lw=0.8)
    ee.plot([i-.32,i-.02],[x.mS.median()]*2,color=S.INK,lw=1.4); ee.plot([i+.02,i+.32],[x.mK.abs().median()]*2,color=S.INK,lw=1.4)
ee.set_yscale('log'); ee.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v,p:f'{v:g}')); ee.set_xticks(range(3)); ee.set_xticklabels([f"{e}\n(share {g[g.EcoType==e].p.median():.2f})" for e in E])
ee.set_ylabel('Day flux size (mg C m⁻² d⁻¹)'); S.title(ee,'e','Day flux size by ecosystem')
S.callout(ee,0.97,0.03,'Same source-day share;\nsmaller days in shrublands',ha='right',va='bottom')
h=[Line2D([],[],ls='',marker='o',mfc=S.SOURCE,mec='white',ms=6,label='source days'),Line2D([],[],ls='',marker='o',mfc='white',mec=S.SINK,ms=6,label='sink days (|flux|)')]+[Line2D([],[],ls='',marker=m,mfc='#888',mec='#888',ms=5,label=e.lower()) for e,m in MK.items()]
fig.legend(handles=h,loc='lower center',ncol=5,frameon=False,bbox_to_anchor=(0.55,0.0))
fig.savefig(os.path.join(FIG,'fig1_switching.png')); print('ok')
