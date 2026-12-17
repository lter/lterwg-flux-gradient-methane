import pandas as pd,numpy as np
d=pd.read_pickle('neon_30min.pkl')
d['fx']=np.where(d.obs,d.CH4_mgC_30min,np.nan); d['day_obs']=d.obs&(d.SW>0)
agg=d.groupby(['SITE_ID','day']).agg(EcoType=('EcoType','first'),n_obs=('obs','sum'),n_day_obs=('day_obs','sum'),flux=('fx','mean'),sd=('fx','std'),
    Tair=('Tair','mean'),Tsoil=('Tsoil','mean'),VSWC=('VSWC','mean'),VSWC_deep=('VSWC_deep','mean'),VPD=('VPD','mean'),SW=('SW','mean'),precip=('precip','sum')).reset_index()
exec(open('/home/claude/nd/features.py').read())
agg=add_features(agg)
agg['frac_daytime_obs']=agg.n_day_obs/agg.n_obs
o=agg[agg.n_obs>=6].copy(); o['src']=o.flux>0; o['se']=o.sd/np.sqrt(o.n_obs); o['confident']=o.flux.abs()>2*o.se
o['method']='GF'
o.to_csv('neon_daily_observed.csv.gz',index=False)
print('days',len(o),'sites',o.SITE_ID.nunique(),'sink',(~o.src).sum(),'confident',o.confident.sum(),'median daytime frac',o.frac_daytime_obs.median())
print(o.groupby('SITE_ID').agg(days=('src','size'),pct_src=('src','mean')).round(2).T.to_string())
