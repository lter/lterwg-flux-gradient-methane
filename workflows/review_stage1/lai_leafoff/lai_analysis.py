import pandas as pd,numpy as np
from scipy.stats import spearmanr, mannwhitneyu
rng=np.random.default_rng(2)
L=pd.read_csv('site_lai_8day.csv',parse_dates=['date']).dropna()
L['doy']=L.date.dt.dayofyear
# smooth climatology by DOY (circular 3-composite window)
clim={}
for s,x in L.groupby('SITE_ID'):
    m=x.groupby('doy').LAI.mean().sort_index()
    full=pd.Series(np.nan,index=range(1,367)); full[m.index]=m.values
    full=pd.concat([full.iloc[-40:],full,full.iloc[:40]]).interpolate().rolling(17,center=True,min_periods=1).mean().iloc[40:-40]
    full.index=range(1,367); clim[s]=full
site=pd.DataFrame([dict(SITE_ID=s,LAI_peak=c.quantile(.95),LAI_min=c.quantile(.05),LAI_mean=c.mean()) for s,c in clim.items()])
site['LAI_amp']=site.LAI_peak-site.LAI_min; site['LAI_minfrac']=site.LAI_min/site.LAI_peak
site.to_csv('site_lai_summary.csv',index=False)
# ---- site level
st=pd.read_csv('/home/claude/site/site_table_wetness.csv')[['SITE_ID','method','EcoType','cls','flux']]
d=st.merge(site,on='SITE_ID')
print(d.groupby('cls')[['LAI_peak','LAI_min','LAI_amp','LAI_minfrac']].median().round(2))
for v in ['LAI_peak','LAI_min','LAI_amp','LAI_minfrac']:
    r,p=spearmanr(d[v],d.flux); print(f'site flux vs {v}: rho={r:+.2f} p={p:.3f}')
wk=d[d.cls.isin(['weak-sink-site','weak-source-site'])]
for v in ['LAI_peak','LAI_min','LAI_amp','LAI_minfrac']:
    a=wk[wk.cls=='weak-source-site'][v]; b=wk[wk.cls=='weak-sink-site'][v]
    u,p=mannwhitneyu(a,b); print(f'weak-source vs weak-sink {v}: AUC={u/len(a)/len(b):.2f} p={p:.3f} (n={len(a)},{len(b)})')
d.to_csv('site_lai_flux.csv',index=False)
# ---- daily: leaf-off vs leaf-on within site
w=pd.read_pickle('/home/claude/site/daily_wetness.pkl')
o=w[w.obs_day & w.flux.notna()].copy(); o['doy']=o.day.dt.dayofyear.clip(upper=366)
o=o[o.SITE_ID.isin(clim)]
o['LAI']=[clim[s][k] for s,k in zip(o.SITE_ID,o.doy)]
o=o.merge(site[['SITE_ID','LAI_peak','LAI_min','LAI_amp']],on='SITE_ID')
o['leaf_frac']=(o.LAI-o.LAI_min)/o.LAI_amp.replace(0,np.nan)
o['frozen']=(o.Tsoil< -1)&(o.T7< -2)
o['wk']=o.day.dt.isocalendar().week.astype(int)+100*o.day.dt.year
def bmean(x):
    b=[g.flux_d.values for _,g in x.groupby('wk')]
    m=[np.mean(np.concatenate([b[i] for i in rng.integers(0,len(b),len(b))])) for _ in range(500)]
    return x.flux_d.mean(),*np.percentile(m,[2.5,97.5])
rows=[]
for (s,m),x in o.groupby(['SITE_ID','method']):
    if x.LAI_amp.iloc[0]<0.8: continue   # deciduous-ish / seasonal canopies only
    off=x[x.leaf_frac<0.2]; on=x[x.leaf_frac>0.8]
    off_thaw=off[off.Tsoil>2]
    if len(off)<15 or len(on)<15: continue
    a=bmean(off); b=bmean(on); c=bmean(off_thaw) if len(off_thaw)>=15 else (np.nan,)*3
    rows.append(dict(SITE_ID=s,method=m,EcoType=x.EcoType.iloc[0],site_class=x.site_class.iloc[0],LAI_peak=x.LAI_peak.iloc[0],LAI_min=x.LAI_min.iloc[0],
      n_off=len(off),off_mean=a[0],off_lo=a[1],off_hi=a[2],sink_share_off=(off.flux_d<0).mean(),
      n_on=len(on),on_mean=b[0],on_lo=b[1],on_hi=b[2],sink_share_on=(on.flux_d<0).mean(),
      n_off_thawed=len(off_thaw),off_thawed_mean=c[0],off_thawed_lo=c[1],off_thawed_hi=c[2],
      sink_share_off_thawed=(off_thaw.flux_d<0).mean() if len(off_thaw) else np.nan))
r=pd.DataFrame(rows).sort_values(['site_class','method'])
pd.set_option('display.width',300); print(r.round(2).to_string())
r.to_csv('leafoff_vs_leafon_by_site.csv',index=False)
r['d_share']=r.sink_share_off-r.sink_share_on
print('\nsites more sink-prone leaf-off:',(r.d_share>0).sum(),'of',len(r),' median change in sink-day share',round(r.d_share.median(),2))
print(r.groupby('site_class')[['sink_share_off','sink_share_on','sink_share_off_thawed']].median().round(2))
# sign test
from scipy.stats import wilcoxon
print('wilcoxon sink share off vs on:',wilcoxon(r.sink_share_off,r.sink_share_on))
