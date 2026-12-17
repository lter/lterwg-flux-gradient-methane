import sys; sys.path.insert(0,'/home/claude/figstyle')
import figstyle as fs, pandas as pd, numpy as np, matplotlib.pyplot as plt
from scipy import stats
fs.apply()
m=pd.read_csv('/home/claude/val/VAL_ERA5_FG_vs_EC_monthly.csv'); x=m[m.meets_min_cov].copy()
x['F']=x.FG_gC_m2_month*12; x['E']=x.EC_gC_m2_month*12
d=pd.read_csv('/home/claude/val/VAL_FG_vs_EC_daily.csv').dropna(subset=['FG_daily_mgC_m2','EC_daily_mgC_m2'])
C={'SE-Sto':'#7a7a76','SE-Svb':fs.VEG,'US-Uaf':fs.WET}; LAB={'SE-Sto':'SE-Sto (mire)','SE-Svb':'SE-Svb (boreal forest)','US-Uaf':'US-Uaf (black spruce)'}
fig,ax=plt.subplots(1,3,figsize=(fs.W,2.7),constrained_layout=True)
a=ax[0]; lim=[-3,25]
a.plot(lim,lim,color=fs.GRID,lw=1,zorder=0)
for s,g in x.groupby('SITE_ID'): a.scatter(g.E,g.F,s=14,color=C[s],lw=0,label=LAB[s])
lr=stats.linregress(x.E,x.F); xx=np.array(lim); a.plot(xx,lr.intercept+lr.slope*xx,color=fs.NET,lw=1.2)
a.set_xlim(lim);a.set_ylim(lim); a.set_xlabel('EC (g C m⁻² yr⁻¹, monthly)'); a.set_ylabel('GF (g C m⁻² yr⁻¹, monthly)')
a.text(.03,.97,f'r = {stats.pearsonr(x.E,x.F)[0]:.2f}, n = {len(x)}\nGF = {lr.intercept:+.2f} + {lr.slope:.2f}·EC',transform=a.transAxes,va='top')
a.legend(frameon=False,loc='lower right',fontsize=7); fs.title(a,'a','Monthly GF vs EC')
a=ax[1]; o=x.assign(dd=x.F-x.E).groupby('SITE_ID').dd.agg(['mean','sem'])
a.bar(range(3),o['mean'],yerr=1.96*o['sem'],color=[C[s] for s in o.index],width=.6,capsize=3)
a.axhline(0,color='#9a9994',lw=.6); a.set_xticks(range(3)); a.set_xticklabels(o.index); a.set_ylabel('Mean GF − EC (g C m⁻² yr⁻¹)')
fs.title(a,'b','Additive offset by tower')
a=ax[2]; sh=d.groupby('SITE_ID').agg(GF=('FG_daily_mgC_m2',lambda v:(v>0).mean()*100),EC=('EC_daily_mgC_m2',lambda v:(v>0).mean()*100))
w=.35; i=np.arange(3)
a.bar(i-w/2,sh.GF,w,color=[C[s] for s in sh.index],label='GF'); a.bar(i+w/2,sh.EC,w,color='white',edgecolor=[C[s] for s in sh.index],lw=1.2,label='EC')
a.set_xticks(i); a.set_xticklabels(sh.index); a.set_ylim(0,105); a.set_ylabel('Source days (%)'); from matplotlib.patches import Patch
a.legend(handles=[Patch(color=fs.NET,label='GF'),Patch(facecolor='white',edgecolor=fs.NET,label='EC')],frameon=False,loc='lower left',fontsize=7)
fs.title(a,'c','Share of source days')
fig.savefig('/home/claude/supp/out/SFig_val_monthly_daily.png'); print(o.round(2)); print(sh.round(0))
