import rasterio, xarray as xr, pandas as pd, numpy as np
st=pd.read_csv('/home/claude/ec/ec_sites.csv')
nc=pd.read_csv('site_gw_root.csv').rename(columns={'Site':'SITE_ID'})
def extract(df):
    pts=list(zip(df.lon,df.lat)); out=df[['SITE_ID','lat','lon']].copy()
    for col,f in [('wtd_m','MeanWaterTabelDepth_meter-from-land-surface.tif'),('wtd_unc_m','WaterTableDepthUncertainty_meter.tif')]:
        with rasterio.open(f) as r:
            v=np.array([a[0] for a in r.sample(pts)],float); v[v==r.nodata]=np.nan; out[col]=v
    z=xr.open_dataset('zroot_cwd80.nc').zroot_cwd80
    out['root_mm']=[float(z.sel(lat=la,lon=lo,method='nearest')) for lo,la in pts]
    return out
chk=extract(nc.head(5)); print(chk.merge(nc,on='SITE_ID').round(2).to_string())
e=extract(st); print(e.round(2).to_string()); e.to_csv('ec_site_wtd_root.csv',index=False)
