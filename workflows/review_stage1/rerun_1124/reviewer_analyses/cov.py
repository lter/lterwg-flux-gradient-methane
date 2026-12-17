import sys; sys.path.insert(0,'/home/claude/figstyle')
import figstyle as fs, pandas as pd, numpy as np, matplotlib.pyplot as plt
fs.apply()
ECO={'Forest':'#009E73','Grassland':'#E69F00','Shrubland':'#56B4E9'}
L=pd.read_csv('/home/claude/supp/gf_era5_vs_lut.csv')
g=pd.read_pickle('/home/claude/noprior/np30.pkl'); g=g[g.SITE_ID.isin(L.SITE_ID)]
g['ym']=pd.to_datetime(g.Date).dt.to_period('M')
# GF observed day = >=6 observed half-hours
dd=g.groupby(['SITE_ID','EcoType','ym','Date']).obs.sum().reset_index(); dd['oday']=dd.obs>=6
gm=dd.groupby(['SITE_ID','EcoType','ym']).agg(hh=('obs','sum'),odays=('oday','sum'),days=('Date','size')).reset_index()
gm['share']=gm.hh/(gm.days*48)
gm['covered']=gm.odays>=1
e=pd.read_csv('/home/claude/ec/ec_gapfilled_30min.csv.gz',usecols=['SITE_ID','lst','obs'])
e=e[e.SITE_ID!='US-JRn']; s=pd.read_csv('/home/claude/ec/ec_sites.csv').set_index('SITE_ID')
e['ym']=pd.to_datetime(e.lst).dt.to_period('M')
em=e.groupby(['SITE_ID','ym']).obs.agg(['sum','size']).reset_index(); em['share']=em['sum']/em['size']; em['covered']=em.share>=0.10
em['EcoType']=em.SITE_ID.map(s.EcoType)
gm.to_csv('gf_site_month_coverage.csv',index=False); em.to_csv('ec_site_month_coverage.csv',index=False)
fig,ax=plt.subplots(2,2,figsize=(fs.W,5.2),constrained_layout=True,gridspec_kw={'width_ratios':[2.2,1]})
# a GF sites per year-month
a=ax[0,0]; c=gm[gm.covered].groupby(['ym','EcoType']).SITE_ID.nunique().unstack(fill_value=0)
idx=pd.period_range(gm[gm.covered].ym.min(),gm[gm.covered].ym.max(),freq='M'); c=c.reindex(idx,fill_value=0)
x=np.arange(len(c)); b=np.zeros(len(c))
for k in ECO:
    if k in c: a.bar(x,c[k],bottom=b,width=.85,color=ECO[k],label=k,lw=0); b+=c[k].values
yr=[i for i,p in enumerate(c.index) if p.month==1]; a.set_xticks(yr,[str(c.index[i].year) for i in yr]); a.set_xlim(-1,len(c))
a.set_ylabel('Sites with observed days'); fs.title(a,'a','GF sites (NEON)')
a.legend(frameon=False,ncol=3,loc='upper left',fontsize=7)
a2=a.twinx(); sh=gm.groupby('ym').share.median().reindex(idx)
a2.plot(x,100*sh.values,color=fs.INK,lw=1.2); a2.set_ylabel('Observed half-hours, median (%)'); a2.set_ylim(0,max(25,100*sh.max()*1.15)); a2.spines['right'].set_visible(True)
# b GF by calendar month
a=ax[0,1]; m=gm.copy(); m['mo']=m.ym.dt.month
cm=m[m.covered].groupby(['mo','EcoType']).size().unstack(fill_value=0).reindex(range(1,13),fill_value=0); b=np.zeros(12)
for k in ECO:
    if k in cm: a.bar(range(1,13),cm[k],bottom=b,width=.85,color=ECO[k],lw=0); b+=cm[k].values
a.set_xticks(range(1,13),list('JFMAMJJASOND')); a.set_ylabel('Site-months with observed days'); fs.title(a,'b','GF, calendar month')
# c EC sites per year
a=ax[1,0]; ce=em[em.covered]; ce=ce.assign(y=ce.ym.dt.year).groupby(['y','EcoType']).SITE_ID.nunique().unstack(fill_value=0)
ys=range(int(ce.index.min()),int(ce.index.max())+1); ce=ce.reindex(ys,fill_value=0); b=np.zeros(len(ce))
for k in ECO:
    if k in ce: a.bar(list(ys),ce[k],bottom=b,width=.8,color=ECO[k],lw=0); b+=ce[k].values
a.set_xticks(list(ys)[::3]); a.set_ylabel('Towers with ≥ 1 covered month'); fs.title(a,'c','EC towers')
a3=a.twinx(); sh=em[em['sum']>0].assign(y=em.ym.dt.year).groupby('y').share.median().reindex(ys); a3.plot(list(ys),100*sh.values,color=fs.INK,lw=1.2,marker='o',ms=2.5)
a3.set_ylabel('Observed half-hours, median (%)'); a3.set_ylim(0,100); a3.spines['right'].set_visible(True)
a=ax[1,1]; m=em.copy(); m['mo']=m.ym.dt.month
cm=m[m.covered].groupby(['mo','EcoType']).size().unstack(fill_value=0).reindex(range(1,13),fill_value=0); b=np.zeros(12)
for k in ECO:
    if k in cm: a.bar(range(1,13),cm[k],bottom=b,width=.85,color=ECO[k],lw=0); b+=cm[k].values
a.set_xticks(range(1,13),list('JFMAMJJASOND')); a.set_ylabel('Covered site-months'); fs.title(a,'d','EC, calendar month')
fig.savefig('SuppFig_coverage.png',dpi=300)
# stats
print('GF sites',gm.SITE_ID.nunique(),'months',gm.ym.min(),gm.ym.max())
print('GF covered site-months',gm.covered.sum(),'of',len(gm),'; median share %.1f%%'%(100*gm.share.median()))
w=gm.assign(mo=gm.ym.dt.month); print('GF winter (DJF) covered share %.2f vs JJA %.2f'%(w[w.mo.isin([12,1,2])].covered.mean(),w[w.mo.isin([6,7,8])].covered.mean()))
print('GF median observed share DJF %.1f JJA %.1f'%(100*w[w.mo.isin([12,1,2])].share.median(),100*w[w.mo.isin([6,7,8])].share.median()))
print('GF sites per year:',gm[gm.covered].assign(y=gm.ym.dt.year).groupby('y').SITE_ID.nunique().to_dict())
print('GF months w covered per site median',gm[gm.covered].groupby('SITE_ID').size().median(),gm[gm.covered].groupby('SITE_ID').size().min())
print('EC towers',em.SITE_ID.nunique(),'covered site-months',em.covered.sum(),'median share %.1f%%'%(100*em[em.covered].share.median()))
w=em.assign(mo=em.ym.dt.month); print('EC DJF covered share %.2f JJA %.2f'%(w[w.mo.isin([12,1,2])].covered.mean(),w[w.mo.isin([6,7,8])].covered.mean()))
print('EC years',em.ym.min(),em.ym.max(), 'towers per year',em[em.covered].assign(y=em.ym.dt.year).groupby('y').SITE_ID.nunique().to_dict())
