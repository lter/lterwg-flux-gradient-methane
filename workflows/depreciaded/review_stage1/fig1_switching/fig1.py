import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.gridspec import GridSpec
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':0.6})
CL=['strong sink','weak sink','weak source','strong source']
COL={'strong sink':'#2166ac','weak sink':'#92c5de','weak source':'#f4a582','strong source':'#b2182b'}
MK={'Forest':'o','Grassland':'s','Shrubland':'^'}
g=pd.read_csv('site_daystats.csv',index_col=0)
for c in ['mS','mK','dmean']: g[c]*=48
d=pd.read_pickle('/home/claude/nd/alldays.pkl'); d=d[d.obs_day & d.flux.notna() & d.SITE_ID.isin(g.index)].copy()
d['f']=d.flux*48; d['dc']=np.digitize(d.f,[-1,0,5],right=True)  # 0 SS,1 WK,2 WS,3 SR
d['day']=pd.to_datetime(d.day)
N=120
order=[]
for c in CL: order+=list(g[g.cls==c].sort_values('p').index)
M=np.full((len(order),N),np.nan)
for i,s in enumerate(order):
    x=d[d.SITE_ID==s].sort_values('day')
    # densest year
    yr=x.day.dt.year.value_counts().idxmax(); x=x[x.day.dt.year>=yr].head(N)
    M[i,:len(x)]=x.dc.values
fig=plt.figure(figsize=(7.2,7.6))
gs=GridSpec(2,4,height_ratios=[1.35,1],hspace=0.38,wspace=0.55,left=0.11,right=0.98,top=0.95,bottom=0.08)
ax=fig.add_subplot(gs[0,:])
cm=ListedColormap([COL[c] for c in CL]); cm.set_bad('#f2f2f2')
ax.imshow(np.ma.masked_invalid(M),aspect='auto',cmap=cm,norm=BoundaryNorm([-.5,.5,1.5,2.5,3.5],4),interpolation='nearest')
ax.set_yticks(range(len(order))); ax.set_yticklabels(order,fontsize=4.2)
y0=0
for c in CL:
    n=(g.cls==c).sum()
    ax.annotate('',xy=(-0.105,1-(y0)/len(order)),xytext=(-0.105,1-(y0+n)/len(order)),xycoords='axes fraction',arrowprops=dict(arrowstyle='-',color=COL[c],lw=4))
    if y0: ax.axhline(y0-0.5,color='white',lw=1.5)
    y0+=n
ax.set_xlim(-0.5,N-0.5); ax.set_xlabel('Observed day (first 120 observed days from the best-sampled year)')
ax.set_title('A  Day class at each site',loc='left',fontweight='bold',fontsize=8.5)
ax.spines['left'].set_visible(False); ax.tick_params(axis='y',length=0)
from matplotlib.patches import Patch
ax.legend([Patch(color=COL[c]) for c in CL],[c+' day' for c in CL],ncol=4,frameon=False,fontsize=6.5,loc='lower right',bbox_to_anchor=(1,0.995),handlelength=1.2,columnspacing=1)
# B
b=fig.add_subplot(gs[1,0])
for c in CL:
    for e,m in MK.items():
        x=g[(g.cls==c)&(g.EcoType==e)]
        b.scatter(x.p,x.flux,c=COL[c],marker=m,s=16,edgecolor='white',lw=0.5,zorder=3)
b.set_yscale('symlog',linthresh=1); b.axhline(0,color='#999',lw=0.6); b.axvline(0.5,color='#999',lw=0.6,ls='--')
b.set_xlabel('Share of source days'); b.set_ylabel('Site flux (mg C m⁻² d⁻¹)')
b.set_title('B  Sign follows\nsource-day share',loc='left',fontweight='bold',fontsize=8)
b.set_yticks([-10,-1,0,1,10,100]); b.set_yticklabels(['−10','−1','0','1','10','100'])
# C amplitude by class
c_=fig.add_subplot(gs[1,1])
rng=np.random.default_rng(0)
for i,c in enumerate(CL):
    x=g[g.cls==c]
    for e,m in MK.items():
        xx=x[x.EcoType==e]; c_.scatter(i+rng.uniform(-.18,.18,len(xx)),xx.mS,c=COL[c],marker=m,s=14,edgecolor='white',lw=0.5,zorder=3)
        c_.scatter(i+rng.uniform(-.18,.18,len(xx)),xx.mK.abs(),facecolor='none',edgecolor=COL[c],marker=m,s=14,lw=0.7,zorder=3)
    c_.plot([i-.3,i+.3],[x.mS.median()]*2,color='#333',lw=1.2); c_.plot([i-.3,i+.3],[x.mK.abs().median()]*2,color='#333',lw=1.2,ls=':')
c_.set_yscale('log'); c_.set_xticks(range(4)); c_.set_xticklabels(['strong\nsink','weak\nsink','weak\nsource','strong\nsource'],fontsize=5.6)
c_.set_ylabel('Mean day flux size (mg C m⁻² d⁻¹)')
c_.set_title('C  Strength follows\nday flux size',loc='left',fontweight='bold',fontsize=8)
# D composition by ecotype
dd=fig.add_subplot(gs[1,2])
E=['Forest','Grassland','Shrubland']
ct=pd.crosstab(g.EcoType,g.cls)[CL].loc[E]; sh=ct.div(ct.sum(1),axis=0)
left=np.zeros(3)
for c in CL:
    dd.barh(range(3),sh[c],left=left,color=COL[c],edgecolor='white',lw=0.6,height=0.65); left+=sh[c].values
dd.set_yticks(range(3)); dd.set_yticklabels([f'{e}\n(n = {ct.loc[e].sum()})' for e in E],fontsize=6.5); dd.invert_yaxis()
dd.set_xlabel('Share of sites'); dd.set_xlim(0,1)
dd.set_title('D  Site classes by\necosystem type',loc='left',fontweight='bold',fontsize=8)
# E magnitude & p by ecotype
ee=fig.add_subplot(gs[1,3])
for i,e in enumerate(E):
    x=g[g.EcoType==e]
    ee.scatter(i+rng.uniform(-.15,.15,len(x))-0.12,x.mS,c='#b2182b',s=9,marker=MK[e],edgecolor='white',lw=0.4,alpha=0.85)
    ee.scatter(i+rng.uniform(-.15,.15,len(x))+0.12,x.mK.abs(),facecolor='none',edgecolor='#2166ac',s=9,marker=MK[e],lw=0.6)
    ee.plot([i-.3,i+.06],[x.mS.median()]*2,color='#333',lw=1.2); ee.plot([i-.06,i+.3],[x.mK.abs().median()]*2,color='#333',lw=1.2,ls=':')
ee.set_yscale('log'); ee.set_xticks(range(3)); ee.set_xticklabels([f"{l}\n({g[g.EcoType==e].p.median():.2f})" for l,e in zip(['Forest','Grass-\nland','Shrub-\nland'],E)],fontsize=5.8)
ee.set_ylabel('Mean day flux size (mg C m⁻² d⁻¹)')
ee.set_title('E  Day flux size\nby ecosystem',loc='left',fontweight='bold',fontsize=8)
fig.savefig('fig1_switching.png',dpi=300); print('ok')
