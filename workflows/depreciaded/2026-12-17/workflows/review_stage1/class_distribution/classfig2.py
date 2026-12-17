import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9})
INK='#1f1f1e'; MUTED='#6b6b68'
CL=['strong sink','weak sink','weak source','strong source']
COL={'strong sink':'#184f95','weak sink':'#8fbcf0','weak source':'#f2a3a2','strong source':'#b8302f'}
BAND={'strong sink':'#e3edf9','weak sink':'#f1f6fd','weak source':'#fdf1f1','strong source':'#f9e2e2'}
T=lambda v: np.arcsinh(np.asarray(v,float))
EDGE=[-np.inf,-1,0,5,np.inf]
def cls(v): return pd.Series(pd.cut(np.asarray(v,float),EDGE,labels=CL))
EXC=['KONA','US-JRn']
w=pd.read_pickle('/home/claude/site/daily_wetness.pkl'); w=w[~w.SITE_ID.isin(EXC)]; D=w[w.obs_day & w.flux_d.notna()].copy(); D['v']=D.flux_d
M=pd.read_csv('/home/claude/site/monthly_flux_wetness.csv').dropna(subset=['flux']); M=M[~M.SITE_ID.isin(EXC)]; M['v']=M.flux
S=pd.read_csv('/home/claude/memo/sites_memo.csv'); S=S[~S.SITE_ID.isin(EXC)]; S['v']=S.flux
ROWS=['All','Forest','Grassland','Shrubland']
xlim=(T(-120),T(250)); ticks=[-100,-10,-1,0,1,5,20,100]
fig,axs=plt.subplots(1,3,figsize=(16,7.4),sharey=True,gridspec_kw=dict(wspace=0.06))
for ax,(name,df,unit,mode) in zip(axs,[('A  Days',D,'days','kde'),('B  Months',M,'months','kde'),('C  Sites',S,'sites','dots')]):
    lo,hi=xlim
    for c,a,b in zip(CL,EDGE[:-1],EDGE[1:]):
        ax.axvspan(max(T(a),lo),min(T(b),hi),color=BAND[c],zorder=0,lw=0)
    for b in [-1,0,5]: ax.axvline(T(b),color='white',lw=1.5,zorder=1)
    for i,r in enumerate(ROWS):
        y0=len(ROWS)-1-i; x=df if r=='All' else df[df.EcoType==r]; v=x.v.dropna().values
        if mode=='kde':
            xs=np.linspace(lo,hi,600); k=gaussian_kde(T(v),bw_method=0.08)(xs); k=k/k.max()*0.7
            ax.plot(xs,y0+k,color='#111110',lw=2.0 if r=='All' else 1.6,zorder=4,solid_joinstyle='round')
            ax.plot([lo,hi],[y0,y0],color='#111110',lw=0.6,zorder=4)
        else:
            rng=np.random.default_rng(i); jit=rng.uniform(0.1,0.62,len(v))
            ax.scatter(T(v),y0+jit,s=34,c=[COL[c] for c in cls(v)],edgecolor='white',lw=0.8,zorder=4)
        p=cls(v).value_counts(normalize=True).reindex(CL).fillna(0)
        for c,a,b in zip(CL,EDGE[:-1],EDGE[1:]):
            xm=T({'strong sink':-8,'weak sink':-0.5,'weak source':1.5,'strong source':11}[c])
            ax.text(xm,y0-0.05,f'{p[c]*100:.0f}%',ha='center',va='top',fontsize=7.5,color=COL[c] if c in ('strong sink','strong source') else ('#256abf' if c=='weak sink' else '#c23d3c'),fontweight='bold' if r=='All' else 'normal')
        ax.text(hi-0.08,y0-0.05,f'n = {len(v):,}',ha='right',va='top',fontsize=7.5,color=MUTED)
    ax.set_xlim(lo,hi); ax.set_ylim(-0.42,len(ROWS)-0.05)
    ax.set_xticks(T(ticks)); ax.set_xticklabels([str(t) for t in ticks],fontsize=8,color=MUTED)
    ax.set_xlabel('CH4 flux, mg C m⁻² d⁻¹ (asinh scale)',color=MUTED)
    ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
    ax.set_title(name,loc='left',fontsize=12,fontweight='bold',color=INK,pad=8)
axs[0].set_yticks([len(ROWS)-1-i+0.35 for i in range(len(ROWS))]); axs[0].set_yticklabels(ROWS,fontsize=10,color=INK)
axs[0].get_yticklabels()[0].set_fontweight('bold')
h=[plt.Rectangle((0,0),1,1,color=COL[c]) for c in CL]
fig.legend(h,['Strong sink (≤ −1)','Weak sink (−1 to 0)','Weak source (0 to 5)','Strong source (> 5)'],loc='upper center',ncol=4,frameon=False,fontsize=9.5,bbox_to_anchor=(0.5,1.04),title='Class bands (shaded) and site dots, mg C m⁻² d⁻¹',title_fontsize=9)
fig.text(0.01,-0.03,'Days and months: density of observations, scaled to the same peak height in each row. Sites: one dot per site mean. Percentages: share of that row in each class.',fontsize=8,color=MUTED)
fig.savefig('ch4_class_distribution_ridges.png',dpi=200,bbox_inches='tight',facecolor='white')
