import pandas as pd, numpy as np, time
from sklearn.ensemble import RandomForestRegressor
t=time.time()
F='/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/METHANE/OUTPUT/NEON_ERA5_gapfilled_30min.csv.gz'
d=pd.read_csv(F,usecols=['SITE_ID','Year','Date','month','doy','hour_num','season','EcoType','ERA5_Tair_C','ERA5_Tsoil_C','ERA5_VSWC','ERA5_VSWC_deep','ERA5_precip_mm','ERA5_SW_Wm2','ERA5_VPD_kPa','tair_roll7','precip_roll7','Tair_VSWC','climatological_CH4_mgC_30min','CH4_mgC_30min','observed_flux','gapfilled_CH4_mgC_30min'])
print('read',len(d),time.time()-t,flush=True)
d['sin_hour']=np.sin(2*np.pi*d.hour_num/24); d['cos_hour']=np.cos(2*np.pi*d.hour_num/24)
d['season_c']=d.season.astype('category').cat.codes
eco=pd.get_dummies(d.EcoType,prefix='eco').astype(int); d=pd.concat([d,eco],axis=1)
W=['ERA5_Tair_C','ERA5_Tsoil_C','ERA5_VSWC','ERA5_VSWC_deep','ERA5_precip_mm','ERA5_SW_Wm2','ERA5_VPD_kPa','tair_roll7','precip_roll7','Tair_VSWC','sin_hour','cos_hour','doy','month','season_c']+list(eco.columns)
d['obs']=d.observed_flux.astype(str).str.upper().eq('TRUE')&d.CH4_mgC_30min.notna()
ok=d[W].notna().all(axis=1)
tr=d[d.obs&ok]; print('train',len(tr),flush=True)
rf=RandomForestRegressor(n_estimators=200,min_samples_leaf=5,max_features=0.33,oob_score=True,n_jobs=-1,random_state=1).fit(tr[W],tr.CH4_mgC_30min)
print('OOB R2 no-prior %.3f'%rf.oob_score_, time.time()-t,flush=True)
d['pred_np']=np.nan; d.loc[ok,'pred_np']=rf.predict(d.loc[ok,W])
d['gf_np']=d.CH4_mgC_30min.where(d.obs,d.pred_np)
imp=pd.Series(rf.feature_importances_,W).sort_values(ascending=False); print(imp.head(10))
d[['SITE_ID','Year','Date','month','hour_num','EcoType','obs','CH4_mgC_30min','gapfilled_CH4_mgC_30min','gf_np']].to_pickle('np30.pkl')
print('done',time.time()-t)
