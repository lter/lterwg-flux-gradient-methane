import pandas as pd,numpy as np
m=pd.read_csv('/home/claude/site/monthly_flux_wetness.csv')
a=pd.read_pickle('/home/claude/nd/alldays.pkl')
T=a.groupby(['SITE_ID','Year','month'])[['Tsoil','Tair']].mean().reset_index()
m=m.merge(T,on=['SITE_ID','Year','month'],how='left')
L=pd.read_csv('/home/claude/lai/site_lai_8day.csv',parse_dates=['date']).dropna(); L['month']=L.date.dt.month
Lm=L.groupby(['SITE_ID','month']).LAI.mean().rename('LAI_m').reset_index()
pk=L.groupby('SITE_ID').LAI.quantile(.95).rename('LAI_peak')
m=m.merge(Lm,on=['SITE_ID','month'],how='left').merge(pk,on='SITE_ID',how='left')
m['LAI_rel']=(m.LAI_m/m.LAI_peak).clip(0,1)
s=pd.read_csv('/home/claude/matrix/matrix_site_data.csv')[['SITE_ID','cls','soil_sink_SMUD','herb_wetland_1000m','water_1000m','root_m','wtd_m','GPP_gC','vertisol','EcoType']]
m=m.drop(columns=['cls','EcoType']).merge(s,on='SITE_ID',how='left')
m['wet_land']=(m.herb_wetland_1000m+m.water_1000m).clip(0,1)
m['reach']=(m.root_m/m.wtd_m.clip(lower=0.05)).clip(0,1)
m['T']=m.Tsoil.fillna(m.Tair)
g=pd.read_csv('/home/claude/nd/site_groups_25km.csv'); print(g.columns.tolist())
m=m.merge(g,on='SITE_ID',how='left')
print(m[['T','LAI_rel','sat_rz','wet_land','reach','soil_sink_SMUD']].describe().round(2).T)
m.to_pickle('monthly.pkl'); print(m.shape, m.SITE_ID.nunique())
