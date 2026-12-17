import pandas as pd,numpy as np
d=pd.read_pickle('ec_full.pkl')
d['day']=pd.to_datetime(d.lst.dt.date)
d['hh_flux']=np.where(d.obs,d.FCH4_mgC_30min*(1800/d.res_s),np.nan)  # per-30-min equivalent rate
agg=d.groupby(['SITE_ID','day']).agg(n_obs=('obs','sum'),n_rec=('obs','size'),res_s=('res_s','first'),
    flux=('hh_flux','mean'),sd=('hh_flux','std'),
    Tair=('Tair','mean'),Tsoil=('Tsoil','mean'),VSWC=('VSWC','mean'),VSWC_deep=('VSWC_deep','mean'),
    VPD=('VPD','mean'),SW=('SW','mean'),precip=('precip','sum')).reset_index()
agg['step_per_day']=86400/agg.res_s
agg=agg.sort_values(['SITE_ID','day'])
g=agg.groupby('SITE_ID')
for k in [3,7,30]:
    agg[f'P{k}']=g.precip.transform(lambda x:x.rolling(k,min_periods=1).sum())
agg['dVSWC3']=agg.VSWC-g.VSWC.shift(3)
agg['T7']=g.Tair.transform(lambda x:x.rolling(7,min_periods=1).mean())
for v in ['VSWC','VSWC_deep','Tair','Tsoil']:
    agg[v+'_anom']=agg[v]-g[v].transform('mean')
    agg[v+'_z']=agg[v+'_anom']/g[v].transform('std')
agg['doy']=agg.day.dt.dayofyear; agg['sin_doy']=np.sin(2*np.pi*agg.doy/365.25); agg['cos_doy']=np.cos(2*np.pi*agg.doy/365.25)
agg['month']=agg.day.dt.month; agg['Year']=agg.day.dt.year
agg['frac_obs']=agg.n_obs/agg.step_per_day
agg['se']=agg.sd/np.sqrt(agg.n_obs)
obs=agg[agg.frac_obs>=0.5].copy()
obs['src']=obs.flux>0
obs['confident']=(obs.flux.abs()>2*obs.se)
obs.to_csv('ec_daily_observed.csv.gz',index=False)
print('observed days',len(obs),'sites',obs.SITE_ID.nunique(),'sink days',(~obs.src).sum(),'confident',obs.confident.sum(),'confident sink',(obs.confident&~obs.src).sum())
print(obs.groupby('SITE_ID').agg(days=('src','size'),pct_src=('src','mean'),pct_conf=('confident','mean')).round(2).to_string())
