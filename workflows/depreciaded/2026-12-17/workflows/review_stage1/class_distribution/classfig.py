import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9})
INK='#1f1f1e'; MUTED='#6b6b68'
CL=['strong sink','weak sink','weak source','strong source']
COL={'strong sink':'#184f95','weak sink':'#8fbcf0','weak source':'#f2a3a2','strong source':'#b8302f'}
TXT={'strong sink':'white','weak sink':INK,'weak source':INK,'strong source':'white'}
def cls(v): return pd.cut(v,[-np.inf,-1,0,5,np.inf],labels=CL,right=True)
# days
EXC=['KONA','US-JRn']
w=pd.read_pickle('/home/claude/site/daily_wetness.pkl'); w=w[~w.SITE_ID.isin(EXC)]; D=w[w.obs_day & w.flux_d.notna()].copy()
D['c']=D.day_class.str.replace('-day','').str.replace('-',' ')
D['sc']=D.site_class.str.replace('-site','').str.replace('-',' ')
# months
M=pd.read_csv('/home/claude/site/monthly_flux_wetness.csv').dropna(subset=['flux']); M=M[~M.SITE_ID.isin(EXC)]; M['c']=cls(M.flux).astype(str)
# sites
S=pd.read_csv('/home/claude/memo/sites_memo.csv'); S=S[~S.SITE_ID.isin(EXC)]; S['c']=S.cls
S=S.merge(M.groupby('SITE_ID').method.first().rename('method'),on='SITE_ID',how='left') if 'method' not in S else S
def rows(df,unit):
    out=[('All',df)]+[(e,df[df.EcoType==e]) for e in ['Forest','Grassland','Shrubland']]+[('Gradient flux (GF)',df[df.method=='GF']),('Eddy covariance (EC)',df[df.method=='EC'])]
    return [(lab,x.c.value_counts(normalize=True).reindex(CL).fillna(0).values,len(x),x.SITE_ID.nunique()) for lab,x in out]
def panel(ax,R,title,unit,sub):
    y=np.arange(len(R))[::-1].astype(float); y[:4]+=0.6   # gap between ecotype block and method block
    for (lab,p,n,ns),yy in zip(R,y):
        left=0
        for c,v in zip(CL,p):
            ax.barh(yy,v,left=left,color=COL[c],edgecolor='white',linewidth=1.5,height=0.72)
            if v>=0.07: ax.text(left+v/2,yy,f'{v*100:.0f}%',ha='center',va='center',fontsize=8,color=TXT[c])
            left+=v
        ax.text(1.02,yy,f'{n:,} {unit}' + ('' if unit=='sites' else f' · {ns} sites'),va='center',fontsize=7.5,color=MUTED)
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in R],color=INK,fontweight='normal')
    ax.get_yticklabels()[0].set_fontweight('bold')
    ax.set_xlim(0,1); ax.set_xticks([0,.25,.5,.75,1]); ax.set_xticklabels(['0','25','50','75','100%'],color=MUTED,fontsize=8)
    ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
    ax.set_title(title,loc='left',fontsize=11,fontweight='bold',color=INK,pad=18); ax.text(0,1.01,sub,transform=ax.transAxes,fontsize=8,color=MUTED,va='bottom')
fig,axs=plt.subplots(2,2,figsize=(15,9.2),gridspec_kw=dict(hspace=0.55,wspace=0.85))
panel(axs[0,0],rows(D,'days'),'A  Days','days','Observed days (≥ 6 half-hours GF; ≥ 50% half-hours EC)')
panel(axs[0,1],rows(M,'months'),'B  Months','months','Site-months with enough observations')
panel(axs[1,0],rows(S,'sites'),'C  Sites','sites','Site mean flux, all years')
# D: day mix within site classes
ax=axs[1,1]; R=[]
for sc in CL:
    x=D[D.sc==sc]; R.append((sc[0].upper()+sc[1:]+'-sites',x.c.value_counts(normalize=True).reindex(CL).fillna(0).values,len(x),x.SITE_ID.nunique()))
y=np.arange(len(R))[::-1]
for (lab,p,n,ns),yy in zip(R,y):
    left=0
    for c,v in zip(CL,p):
        ax.barh(yy,v,left=left,color=COL[c],edgecolor='white',linewidth=1.5,height=0.72)
        if v>=0.07: ax.text(left+v/2,yy,f'{v*100:.0f}%',ha='center',va='center',fontsize=8,color=TXT[c])
        left+=v
    ax.text(1.02,yy,f'{n:,} days · {ns} sites',va='center',fontsize=7.5,color=MUTED)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in R],color=INK); ax.set_xlim(0,1); ax.set_xticks([0,.25,.5,.75,1]); ax.set_xticklabels(['0','25','50','75','100%'],color=MUTED,fontsize=8)
ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
ax.set_title('D  Day classes within each site class',loc='left',fontsize=11,fontweight='bold',color=INK,pad=18); ax.text(0,1.01,'Weak sites switch sign from day to day; the site class is the mix',transform=ax.transAxes,fontsize=8,color=MUTED,va='bottom')
h=[plt.Rectangle((0,0),1,1,color=COL[c]) for c in CL]
fig.legend(h,['Strong sink (≤ −1)','Weak sink (−1 to 0)','Weak source (0 to 5)','Strong source (> 5)'],loc='upper center',ncol=4,frameon=False,fontsize=9.5,bbox_to_anchor=(0.5,1.0),title='CH4 flux class, mg C m⁻² d⁻¹',title_fontsize=9)
fig.text(0.01,0.005,'Same thresholds at every scale. Days and months are pooled, so sites with longer records count more (EC towers dominate days, GF sites dominate months). Tundra sites are grouped with shrubland or grassland.',fontsize=7.5,color=MUTED)
fig.savefig('ch4_class_distribution.png',dpi=200,bbox_inches='tight',facecolor='white')
# table
T=[]
for scale,df in [('day',D),('month',M),('site',S)]:
    for lab,p,n,ns in rows(df,''):
        T.append(dict(scale=scale,group=lab,n=n,n_sites=ns,**{c:round(v,3) for c,v in zip(CL,p)}))
pd.DataFrame(T).to_csv('ch4_class_distribution.csv',index=False); print(pd.DataFrame(T).to_string())
