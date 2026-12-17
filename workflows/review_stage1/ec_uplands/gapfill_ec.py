import pandas as pd, numpy as np
from sklearn.ensemble import RandomForestRegressor
st=pd.read_csv('ec_sites.csv'); fr=[]
for r in st.itertuples():
    h=pd.read_csv(f'{r.SITE_ID}.csv.gz',parse_dates=['lst'])
    h['utc']=h.lst-pd.Timedelta(hours=round(r.lon/15))
    e=pd.read_csv(f'era5_{r.SITE_ID}.csv',parse_dates=['time'])
    e=e.set_index('time').resample('30min').interpolate().reset_index().rename(columns={'time':'utc'})
    e['tair_roll7']=e.temperature_2m.rolling(336,min_periods=48).mean(); e['precip_roll7']=e.precipitation.rolling(336,min_periods=48).sum()/2
    fr.append(h.merge(e,on='utc',how='left'))
d=pd.concat(fr,ignore_index=True)
d=d.rename(columns={'temperature_2m':'Tair','soil_temperature_0_to_7cm':'Tsoil','soil_moisture_0_to_7cm':'VSWC','soil_moisture_7_to_28cm':'VSWC_deep','precipitation':'precip','shortwave_radiation':'SW','vapour_pressure_deficit':'VPD'})
d['Year']=d.lst.dt.year; d['month']=d.lst.dt.month; d['doy']=d.lst.dt.dayofyear; hr=d.lst.dt.hour+d.lst.dt.minute/60
d['sin_hour']=np.sin(2*np.pi*hr/24); d['cos_hour']=np.cos(2*np.pi*hr/24); d['hour_num']=hr.astype(int); d['Date']=d.lst.dt.date
d['season']=d.month.map({12:'DJF',1:'DJF',2:'DJF',3:'MAM',4:'MAM',5:'MAM',6:'JJA',7:'JJA',8:'JJA',9:'SON',10:'SON',11:'SON'})
d['Tair_VSWC']=d.Tair*d.VSWC; y='FCH4_mgC_30min'; d['obs']=d[y].notna()
for k,cols in [('c1',['SITE_ID','month','hour_num']),('c2',['SITE_ID','season','hour_num']),('c3',['SITE_ID','hour_num'])]:
    d=d.join(d[d.obs].groupby(cols)[y].mean().rename(k),on=cols)
d['clim']=d.c1.fillna(d.c2).fillna(d.c3)
X=['Tair','Tsoil','VSWC','VSWC_deep','precip','SW','VPD','tair_roll7','precip_roll7','Tair_VSWC','sin_hour','cos_hour','doy','clim']
ok=d[X].notna().all(axis=1); tr=d[d.obs&ok]
rf=RandomForestRegressor(n_estimators=300,min_samples_leaf=5,max_features=0.5,oob_score=True,n_jobs=-1,random_state=42).fit(tr[X],tr[y])
print("EC gap-fill RF: OOB R2 %.3f, n=%d training half-hours, %d sites"%(rf.oob_score_,len(tr),d.SITE_ID.nunique()))
d['pred']=np.nan; d.loc[ok,'pred']=rf.predict(d.loc[ok,X]); d['oob_pred']=np.nan; d.loc[tr.index,'oob_pred']=rf.oob_prediction_
d['residual']=d[y]-d.oob_pred; d['gapfilled']=d[y].where(d.obs,d.pred)
d.to_pickle('ec_full.pkl')
d[['SITE_ID','lst','Year','month','obs',y,'pred','gapfilled','residual','Tair','VSWC','VSWC_deep']].to_csv('ec_gapfilled_30min.csv.gz',index=False,compression='gzip')
