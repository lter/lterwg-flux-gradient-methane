import pandas as pd,numpy as np
exec(open('features.py').read())
# EC all days
d=pd.read_pickle('/home/claude/ec/ec_full.pkl'); d['day']=pd.to_datetime(d.lst.dt.date)
d['fx']=np.where(d.obs,d.FCH4_mgC_30min,np.nan)
e=d.groupby(['SITE_ID','day']).agg(n_obs=('obs','sum'),n_rec=('obs','size'),res_s=('res_s','first'),flux=('fx','mean'),sd=('fx','std'),
    Tair=('Tair','mean'),Tsoil=('Tsoil','mean'),VSWC=('VSWC','mean'),VSWC_deep=('VSWC_deep','mean'),VPD=('VPD','mean'),SW=('SW','mean'),precip=('precip','sum')).reset_index()
e=add_features(e); e['frac_obs']=e.n_obs/(86400/e.res_s); e['method']='EC'
e['obs_day']=e.frac_obs>=0.5
st=pd.read_csv('/home/claude/ec/ec_sites.csv')[['SITE_ID','EcoType']]; e=e.merge(st,on='SITE_ID')
# NEON all days
d=pd.read_pickle('neon_30min.pkl'); d['fx']=np.where(d.obs,d.CH4_mgC_30min,np.nan)
n=d.groupby(['SITE_ID','day']).agg(EcoType=('EcoType','first'),n_obs=('obs','sum'),flux=('fx','mean'),sd=('fx','std'),
    Tair=('Tair','mean'),Tsoil=('Tsoil','mean'),VSWC=('VSWC','mean'),VSWC_deep=('VSWC_deep','mean'),VPD=('VPD','mean'),SW=('SW','mean'),precip=('precip','sum')).reset_index()
n=add_features(n); n['method']='GF'; n['obs_day']=n.n_obs>=6
a=pd.concat([e,n],ignore_index=True)
a['se']=a.sd/np.sqrt(a.n_obs); a['src']=a.flux>0; a['confident']=a.flux.abs()>2*a.se
# site attributes
g=pd.concat([pd.read_csv('/home/claude/gw/site_gw_root.csv').rename(columns={'Site':'SITE_ID','root_depth_m':'root_mm'})[['SITE_ID','wtd_m','root_mm']],
             pd.read_csv('/home/claude/gw/ec_site_wtd_root.csv')[['SITE_ID','wtd_m','root_mm']]])
g['log_wtd']=np.log10(g.wtd_m); g['log_root']=np.log10(g.root_mm/1000); g['log_gap_ratio']=g.log_wtd-g.log_root
a=a.merge(g[['SITE_ID','log_wtd','log_root','log_gap_ratio']],on='SITE_ID',how='left')
a.to_pickle('alldays.pkl')
print(a.groupby('method').agg(sites=('SITE_ID','nunique'),days=('day','size'),obs_days=('obs_day','sum')))
print('missing wtd sites:',a[a.log_wtd.isna()].SITE_ID.unique())
