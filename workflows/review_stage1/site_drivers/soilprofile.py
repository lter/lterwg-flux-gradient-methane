import rasterio, numpy as np, pandas as pd, concurrent.futures as cf, os, time
from rasterio.warp import transform
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif,.vrt',GDAL_HTTP_MAX_RETRY='6',GDAL_HTTP_RETRY_DELAY='3',GDAL_HTTP_TIMEOUT='120')
s=pd.read_csv('site_classes.csv')
SG='/vsicurl/https://files.isric.org/soilgrids/latest/data'
D=['0-5cm','5-15cm','15-30cm','30-60cm','60-100cm','100-200cm']
P=['clay','sand','silt','bdod','soc','cfvo','wv0033','wv1500']
def get(a):
    p,d=a
    for k in range(4):
        try:
            with rasterio.open(f'{SG}/{p}/{p}_{d}_mean.vrt') as r:
                xs,ys=transform('EPSG:4326',r.crs,s.lon.tolist(),s.lat.tolist())
                v=np.array([x[0] for x in r.sample(zip(xs,ys))],float); v[v==r.nodata]=np.nan
            return f'{p}_{d}',v
        except Exception as e: err=str(e)[:80]; time.sleep(5)
    print('fail',p,d,err,flush=True); return f'{p}_{d}',np.full(len(s),np.nan)
with cf.ThreadPoolExecutor(4) as ex: out=dict(ex.map(get,[(p,d) for p in P for d in D]))
o=pd.concat([s[['SITE_ID']],pd.DataFrame(out)],axis=1); o.to_csv('site_soilgrids_profile.csv',index=False)
print('done', o.notna().sum().to_dict(),flush=True)
