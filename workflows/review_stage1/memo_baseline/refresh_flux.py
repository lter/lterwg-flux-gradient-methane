# Refresh flux-dependent columns (total flux) in sites_memo.csv and enh_memo/monthly.pkl; predictors and MeMo values unchanged.
import pandas as pd,numpy as np
c=pd.read_csv('/home/claude/site/site_classes.csv')[['SITE_ID','flux','cls','pct_src_months']]
m=pd.read_csv('/home/claude/memo/sites_memo_turb.csv').drop(columns=['flux','cls','pct_src_months']).merge(c,on='SITE_ID',how='left')
m['delta_MeMo']=m.flux-m.soil_sink_MeMo; m['delta_SMUD']=m.flux-m.soil_sink_SMUD; m['delta_MeMo2']=m.flux-m.soil_sink_MeMo2
m.to_csv('/home/claude/memo/sites_memo.csv',index=False)
M=pd.read_pickle('/home/claude/enh_memo/monthly_turb.pkl')
W=pd.read_csv('/home/claude/site/monthly_flux_wetness.csv')[['SITE_ID','Year','month','g','flux']]
n0=len(M); M=M.drop(columns=['g','flux']).merge(W,on=['SITE_ID','Year','month'],how='inner')
M=M.drop(columns=['cls']).merge(c[['SITE_ID','cls']],on='SITE_ID',how='left')
M.to_pickle('/home/claude/enh_memo/monthly.pkl')
print('monthly rows',n0,'->',len(M),'sites',M.SITE_ID.nunique())
old=pd.read_pickle('/home/claude/enh_memo/monthly_turb.pkl'); x=old.merge(M[['SITE_ID','Year','month','flux']],on=['SITE_ID','Year','month'],suffixes=('_t','_tot'))
print('mean |flux change| GF',(x[x.method=='GF'].flux_t-x[x.method=='GF'].flux_tot).abs().max(),' EC',(x[x.method=='EC'].flux_t-x[x.method=='EC'].flux_tot).abs().mean().round(3))
