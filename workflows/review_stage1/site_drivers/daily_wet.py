import pandas as pd,numpy as np
U='/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/review_stage1/site_drivers/'
dp=pd.concat([pd.read_csv(U+'neon_era5land_deep_daily.csv',parse_dates=['time']),pd.read_csv(U+'ec_era5land_deep_daily.csv',parse_dates=['time'])]).rename(columns={'time':'day','sm_28_100':'sm3','sm_100_255':'sm4'})
A=pd.read_pickle('/home/claude/nd/alldays.pkl'); A['day']=pd.to_datetime(A.day).dt.normalize()
A=A.merge(dp,on=['SITE_ID','day'],how='left')
R=pd.read_csv('site_rootzone_soil.csv'); A=A.merge(R[['SITE_ID','rz_depth_m','rz_phi','rz_fc','phi_sub','fc_sub']],on='SITE_ID',how='left')
LB=[(0,.07),(.07,.28),(.28,1.0),(1.0,2.55)]
W=np.array([[max(min(b,z)-a,0) for a,b in LB] for z in A.rz_depth_m.fillna(1.0)]); W=W/W.sum(1,keepdims=True)
A['sm_rz']=(W*A[['VSWC','VSWC_deep','sm3','sm4']].values).sum(1); A.loc[A.sm3.isna(),'sm_rz']=np.nan
A['sat_rz']=A.sm_rz/A.rz_phi; A['above_fc_rz']=(A.sm_rz-A.rz_fc)/(A.rz_phi-A.rz_fc).clip(lower=0.02)
A['sat_deep']=A.sm4/A.phi_sub; A['above_fc_deep']=(A.sm4-A.fc_sub)/(A.phi_sub-A.fc_sub).clip(lower=0.02)
A=A.sort_values(['SITE_ID','day']); g=A.groupby('SITE_ID')
for v in ['sat_rz','above_fc_rz','sat_deep']:
    A[v+'_anom']=A[v]-g[v].transform('mean')
    for k in [3,7,14]: A[f'{v}_mean{k}']=g[v].transform(lambda x:x.rolling(k,min_periods=1).mean())
A['days_above_fc_rz_14']=g.above_fc_rz.transform(lambda x:(x>0).astype(float).rolling(14,min_periods=1).sum())
A['dsat_rz_3']=A.sat_rz-g.sat_rz.shift(3)
A['flux_d']=A.flux*48   # mg C m-2 d-1 (daily mean of observed half-hours)
A['day_class']=pd.cut(A.flux_d,[-np.inf,-1,0,5,np.inf],labels=['strong-sink-day','weak-sink-day','weak-source-day','strong-source-day'])
S=pd.read_csv('site_classes.csv')[['SITE_ID','cls']]; S['site_class']=S.cls.map({'strong sink':'strong-sink-site','weak sink':'weak-sink-site','weak source':'weak-source-site','strong source':'strong-source-site'})
A=A.merge(S[['SITE_ID','site_class']],on='SITE_ID')
A.to_pickle('daily_wetness.pkl')
O=A[A.obs_day&A.flux.notna()]
print('observed days',len(O),'with deep SM',O.sm3.notna().sum())
print(pd.crosstab(O.site_class,O.day_class))
