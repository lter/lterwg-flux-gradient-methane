import pandas as pd, numpy as np
from scipy import stats
d=pd.read_pickle('np30.pkl')
L=pd.read_csv('/home/claude/supp/gf_era5_vs_lut.csv')
sites=L.SITE_ID.tolist(); d=d[d.SITE_ID.isin(sites)]
K=365/1000  # mg C m-2 d-1 -> g C m-2 yr-1
# observed-only balanced: site-month-hour means -> month means of diel -> site mean
o=d[d.obs]
smh=o.groupby(['SITE_ID','month','hour_num']).CH4_mgC_30min.mean().reset_index()
sm=smh.groupby(['SITE_ID','month']).CH4_mgC_30min.mean()*48
obs=sm.groupby('SITE_ID').mean()*K
day=d.groupby(['SITE_ID','Date'])[['gapfilled_CH4_mgC_30min','gf_np']].sum()
era=day.groupby('SITE_ID').mean()*K
R=pd.DataFrame({'observed_balanced':obs,'lut':L.set_index('SITE_ID').flux_scaled_daily_annual_gC_m2_yr,
 'era5_prior_pub':L.set_index('SITE_ID').mean_era5_gapfilled_annual_budget_gC_m2_yr,
 'era5_prior':era.gapfilled_CH4_mgC_30min,'era5_noprior':era.gf_np})
def cls(x): return pd.cut(x/K,[-np.inf,-1,0,5,np.inf],labels=['strong sink','weak sink','weak source','strong source'])
for c in R: R['cls_'+c]=cls(R[c])
R.to_csv('gf_class_by_gapfill.csv')
ref='observed_balanced'
print(R.round(2).to_string())
for c in ['lut','era5_prior_pub','era5_prior','era5_noprior']:
    sa=(np.sign(R[c])==np.sign(R[ref])).sum(); ca=(R['cls_'+c]==R['cls_'+ref]).sum()
    print(f'{c}: sign agree {sa}/{len(R)}, class agree {ca}/{len(R)}, rho {stats.spearmanr(R[c],R[ref])[0]:.2f}')
sa=(np.sign(R.era5_noprior)==np.sign(R.era5_prior)).sum(); ca=(R.cls_era5_noprior==R.cls_era5_prior).sum()
print('noprior vs prior: sign',sa,'class',ca, 'rho %.2f'%stats.spearmanr(R.era5_noprior,R.era5_prior)[0])
print(pd.crosstab(R.cls_observed_balanced,R.cls_era5_noprior))
print('mismatch sign obs vs noprior:',R.index[np.sign(R.era5_noprior)!=np.sign(R[ref])].tolist())
print('obs coverage share', d.obs.mean())
