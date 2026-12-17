import pandas as pd, numpy as np, time
from sklearn.ensemble import RandomForestRegressor
F='/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/METHANE/OUTPUT/NEON_ERA5_gapfilled_30min.csv.gz'
L=pd.read_csv('/home/claude/supp/gf_era5_vs_lut.csv')
d=pd.read_csv(F,usecols=['SITE_ID','Date','month','doy','hour_num','ERA5_Tair_C','ERA5_Tsoil_C','ERA5_VSWC','ERA5_VSWC_deep','ERA5_precip_mm','ERA5_SW_Wm2','ERA5_VPD_kPa','tair_roll7','precip_roll7','Tair_VSWC','CH4_mgC_30min','observed_flux'])
d=d[d.SITE_ID.isin(L.SITE_ID)]
d['sin_hour']=np.sin(2*np.pi*d.hour_num/24); d['cos_hour']=np.cos(2*np.pi*d.hour_num/24)
W=['ERA5_Tair_C','ERA5_Tsoil_C','ERA5_VSWC','ERA5_VSWC_deep','ERA5_precip_mm','ERA5_SW_Wm2','ERA5_VPD_kPa','tair_roll7','precip_roll7','Tair_VSWC','sin_hour','cos_hour','doy']
d['obs']=d.observed_flux.astype(str).str.upper().eq('TRUE')&d.CH4_mgC_30min.notna()
out=[]; r2=[]
for s,g in d.groupby('SITE_ID'):
    ok=g[W].notna().all(axis=1); tr=g[g.obs&ok]
    rf=RandomForestRegressor(n_estimators=150,min_samples_leaf=5,max_features=0.33,oob_score=True,n_jobs=-1,random_state=1).fit(tr[W],tr.CH4_mgC_30min)
    p=pd.Series(np.nan,g.index); p[ok]=rf.predict(g.loc[ok,W])
    gf=g.CH4_mgC_30min.where(g.obs,p)
    out.append(pd.DataFrame({'SITE_ID':s,'Date':g.Date,'gf_sitewx':gf})); r2.append((s,rf.oob_score_,len(tr)))
    print(s,round(rf.oob_score_,3),len(tr),flush=True)
pd.concat(out).to_pickle('sitewx.pkl'); pd.DataFrame(r2,columns=['SITE_ID','oob_r2','n']).to_csv('sitewx_r2.csv',index=False)
