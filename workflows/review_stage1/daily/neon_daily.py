import pandas as pd,numpy as np
f='/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/METHANE/OUTPUT/NEON_ERA5_gapfilled_30min.csv.gz'
cols=['SITE_ID','time.rounded','EcoType','ERA5_Tair_C','ERA5_Tsoil_C','ERA5_VSWC','ERA5_VSWC_deep','ERA5_precip_mm','ERA5_SW_Wm2','ERA5_VPD_kPa','CH4_mgC_30min','observed_flux']
d=pd.read_csv(f,usecols=cols)
keep=pd.read_csv('/home/claude/fx/neon_month_sign.csv').SITE_ID.unique()
d=d[d.SITE_ID.isin(keep)]
co=pd.read_csv('/home/claude/gw/neon_tower_coords.csv').rename(columns={'Site':'SITE_ID'})
d=d.merge(co[['SITE_ID','lon']],on='SITE_ID')
d['utc']=pd.to_datetime(d['time.rounded'],utc=True).dt.tz_localize(None)
d['lst']=d.utc+pd.to_timedelta(d.lon/15,unit='h')
d=d.rename(columns={'ERA5_Tair_C':'Tair','ERA5_Tsoil_C':'Tsoil','ERA5_VSWC':'VSWC','ERA5_VSWC_deep':'VSWC_deep','ERA5_precip_mm':'precip','ERA5_SW_Wm2':'SW','ERA5_VPD_kPa':'VPD'})
d['obs']=d.observed_flux.astype(str).str.upper().eq('TRUE')&d.CH4_mgC_30min.notna()
d['day']=d.lst.dt.floor('D')
d.to_pickle('neon_30min.pkl')
c=d.groupby(['SITE_ID','day']).obs.sum()
print('site-days',len(c),'quantiles of obs per day',c.quantile([.25,.5,.75,.9,.95]).tolist())
for t in [6,12,24]: print('days >=',t,(c>=t).sum())
