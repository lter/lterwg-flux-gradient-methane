def add_features(agg):
    import numpy as np
    agg=agg.sort_values(['SITE_ID','day']).reset_index(drop=True); g=agg.groupby('SITE_ID')
    for k in [3,7,30]: agg[f'P{k}']=g.precip.transform(lambda x:x.rolling(k,min_periods=1).sum())
    agg['dVSWC3']=agg.VSWC-g.VSWC.shift(3)
    agg['T7']=g.Tair.transform(lambda x:x.rolling(7,min_periods=1).mean())
    for v in ['VSWC','VSWC_deep','Tair','Tsoil']:
        agg[v+'_anom']=agg[v]-g[v].transform('mean'); agg[v+'_z']=agg[v+'_anom']/g[v].transform('std')
    agg['doy']=agg.day.dt.dayofyear; agg['sin_doy']=np.sin(2*np.pi*agg.doy/365.25); agg['cos_doy']=np.cos(2*np.pi*agg.doy/365.25)
    agg['month']=agg.day.dt.month; agg['Year']=agg.day.dt.year
    return agg
