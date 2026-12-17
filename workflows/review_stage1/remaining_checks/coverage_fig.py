import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,LogNorm
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8})
INK='#1f1f1e'; MUTED='#6b6b68'
C=pd.read_csv('coverage_site_yearmonth.csv'); Y=pd.read_csv('NEON_ERA5_gapfilled_annual_budget_by_year.csv'); A=pd.read_csv('NEON_ERA5_gapfilled_mean_annual_budget.csv')
E=pd.read_csv('/home/claude/memo/sites_memo.csv')[['SITE_ID','EcoType']]
sites=sorted(C.SITE_ID.unique()); eco=dict(zip(E.SITE_ID,E.EcoType))
def grp(s): return 'Cropland (excluded)' if s=='KONA' else eco.get(s,'Non-upland (excluded)')
order=['Forest','Grassland','Shrubland','Cropland (excluded)','Non-upland (excluded)']
mb=A.set_index('SITE_ID').mean_era5_gapfilled_annual_budget_gC_m2_yr
S=pd.DataFrame(dict(SITE_ID=sites)); S['g']=S.SITE_ID.map(grp); S['gi']=S.g.map(order.index); S['mb']=S.SITE_ID.map(mb)
S=S.sort_values(['gi','mb'],ascending=[True,False]).reset_index(drop=True)
months=pd.period_range('2021-08','2026-08',freq='M').astype(str)
M=C.pivot_table(index='SITE_ID',columns='YearMonth',values='n_obs_halfhours',aggfunc='sum').reindex(index=S.SITE_ID,columns=months)
fig=plt.figure(figsize=(15,11)); gs=fig.add_gridspec(2,2,width_ratios=[2.25,1],height_ratios=[1,0.018],wspace=0.32,hspace=0.09)
ax=fig.add_subplot(gs[0,0]); cm=LinearSegmentedColormap.from_list('b',['#dbe9fb','#6da7ec','#256abf','#0d366b']); cm.set_bad('#f3f2ef')
im=ax.imshow(np.ma.masked_invalid(M.values.astype(float)),aspect='auto',cmap=cm,norm=LogNorm(1,500),interpolation='nearest')
ax.set_yticks(range(len(S))); ax.set_yticklabels(S.SITE_ID,fontsize=7,color=INK)
xt=[i for i,m in enumerate(months) if m.endswith('-01') or i==0]; ax.set_xticks(xt); ax.set_xticklabels([months[i][:4] if months[i].endswith('-01') else 'Aug\n2021' for i in xt],color=MUTED)
prev=None
for i,g in enumerate(S.g):
    if g!=prev:
        if i>0: ax.axhline(i-0.5,color='white',lw=3)
        n=(S.g==g).sum(); ax.text(len(months)+0.6,i+n/2-0.5,f'{g}\n({n})',va='center',fontsize=8,color=INK,fontweight='bold' if 'excluded' not in g else 'normal')
        prev=g
[s.set_visible(False) for s in ax.spines.values()]; ax.tick_params(length=0)
cax=fig.add_subplot(gs[1,0]); cb=fig.colorbar(im,cax=cax,orientation='horizontal'); cb.set_label('Observed half-hours per month (log scale); light grey = none',color=MUTED); cb.outline.set_visible(False)
ax.set_title('A  Observed CH4 half-hours by site and month, Aug 2021 – Aug 2026',loc='left',fontsize=11,fontweight='bold',color=INK,pad=30)
# B: annual budgets by year
ax2=fig.add_subplot(gs[0,1],sharey=ax); ax2.tick_params(labelleft=False); band=1.22
ax2.axvspan(-band,band,color='#f0efec',zorder=0); ax2.axvline(0,color='#bdbcb7',lw=0.8)
yy={s:i for i,s in enumerate(S.SITE_ID)}
Yb=Y[Y.SITE_ID.isin(yy)]
for s,x in Yb.groupby('SITE_ID'):
    v=x.annual_budget_gC_m2_yr.values; i=yy[s]; same=(np.sign(v)==np.sign(v.mean())).all()
    ax2.plot([v.min(),v.max()],[i,i],color='#c9c8c3',lw=1.2,zorder=1)
    ax2.scatter(v,[i]*len(v),s=11,color=np.where(v>=0,'#c23d3c','#256abf'),edgecolor='white',lw=0.4,zorder=3)
    ax2.scatter([v.mean()],[i],marker='|',s=60,color=INK,zorder=4)
    if not same: ax2.text(11,i,'±',va='center',ha='left',fontsize=9,color=INK,fontweight='bold')
ax2.set_xscale('symlog',linthresh=1); ax2.set_xlim(-12,12)
ax2.set_xticks([-10,-3,-1,0,1,3,10]); ax2.set_xticklabels(['−10','−3','−1','0','1','3','10'],color=MUTED)
ax2.set_xlabel('Annual budget, g C m⁻² yr⁻¹ (symlog)',color=MUTED); [s.set_visible(False) for s in ['top','right','left'] for s in [ax2.spines[s]]]
for i,g in enumerate(S.g):
    if i>0 and g!=S.g[i-1]: ax2.axhline(i-0.5,color='white',lw=3)
ax2.set_title('B  Annual budget by year',loc='left',fontsize=11,fontweight='bold',color=INK,pad=30)
n_stable=sum((np.sign(x.annual_budget_gC_m2_yr)==np.sign(x.annual_budget_gC_m2_yr.mean())).all() for _,x in Yb.groupby('SITE_ID'))
sy=sum((np.sign(x.annual_budget_gC_m2_yr)==np.sign(x.annual_budget_gC_m2_yr.mean())).sum() for _,x in Yb.groupby('SITE_ID'))
ax2.text(0,1.004,f'Red = source year, blue = sink year, tick = site mean; grey band = ±1.22 GF offset.\n{n_stable} of {Yb.SITE_ID.nunique()} sites keep one sign every year ({sy} of {len(Yb)} site-years); ± marks sites that change sign.',transform=ax2.transAxes,fontsize=7.5,color=MUTED,va='bottom')
fig.savefig('coverage_and_stability.png',dpi=200,bbox_inches='tight',facecolor='white')
print('stable sites',n_stable,'of',Yb.SITE_ID.nunique(),'| site-years same sign',sy,'of',len(Yb))
# per-year site counts by ecosystem
C['Year']=C.YearMonth.str[:4]; C['g']=C.SITE_ID.map(grp)
print(C[C.n_obs_halfhours>0].groupby(['Year','g']).SITE_ID.nunique().unstack().fillna(0).astype(int))
