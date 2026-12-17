import pandas as pd,numpy as np
d=pd.read_csv('30min_ch4_model_data.csv',usecols=['SITE_ID','hour','month','PAR','CH4_total_mgC_30min','CH4_gradient_mgC_30min','CH4_storage_mgC_30min','CH4_mgC_30min','EcoType','CH4_PAIR_RULE','storage_flux_filled'])
d=d[~d.SITE_ID.isin(['KONA','BARR','TOOL','OSBS','DSNY','LENO_wet','STER'])]  # upland filter refined below
print(len(d),d.SITE_ID.nunique()); print(d.CH4_PAIR_RULE.value_counts())
print((d.CH4_mgC_30min-d.CH4_total_mgC_30min).abs().max())
k=1e6/(12.011*1800)
for c in ['CH4_total_mgC_30min','CH4_gradient_mgC_30min','CH4_storage_mgC_30min']: d[c+'_n']=d[c]*k
d['morn']=d.hour.between(6,9)
g=d.groupby(['SITE_ID','morn']).agg(tot=('CH4_total_mgC_30min',lambda x:(x>0).mean()),grad=('CH4_gradient_mgC_30min',lambda x:(x>0).mean()),
   stor_med=('CH4_storage_mgC_30min_n','median'),grad_med=('CH4_gradient_mgC_30min_n','median'),tot_med=('CH4_total_mgC_30min_n','median'),n=('hour','size')).unstack('morn')
g.to_csv('/tmp/dip_site.csv')
print(g.mean().round(3))
h=d.groupby(['SITE_ID','hour']).agg(tot=('CH4_total_mgC_30min',lambda x:(x>0).mean()),grad=('CH4_gradient_mgC_30min',lambda x:(x>0).mean()),stor=('CH4_storage_mgC_30min_n','median'),gradm=('CH4_gradient_mgC_30min_n','median'),totm=('CH4_total_mgC_30min_n','median')).reset_index()
h.to_csv('/tmp/dip_site_hour.csv',index=False)
print(h.groupby('hour')[['tot','grad','stor','gradm','totm']].mean().round(2).to_string())
