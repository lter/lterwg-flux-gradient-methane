import rasterio, numpy as np, pandas as pd, concurrent.futures as cf, os
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif',GDAL_HTTP_MAX_RETRY='4',GDAL_HTTP_RETRY_DELAY='2')
g=pd.read_csv('domain_sample_4.csv').sample(6000,random_state=1).reset_index(drop=True)
def tile(lat,lon):
    la=int(np.floor(lat/3)*3); lo=int(np.floor(lon/3)*3)
    return f"{'N' if la>=0 else 'S'}{abs(la):02d}{'E' if lo>=0 else 'W'}{abs(lo):03d}"
g['tile']=[tile(a,b) for a,b in zip(g.lat,g.lon)]
def run(t):
    d=g[g.tile==t]; f=f'/vsicurl/http://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif'
    try:
        with rasterio.open(f) as ds: v=[x[0] for x in ds.sample(zip(d.lon,d.lat))]
    except Exception: v=[np.nan]*len(d)
    return pd.Series(v,index=d.index)
with cf.ThreadPoolExecutor(12) as ex: lc=pd.concat(list(ex.map(run,g.tile.unique())))
g['lc']=lc.reindex(g.index); g.to_csv('domain_sample_lc.csv',index=False)
print(g.lc.value_counts(dropna=False).to_dict())
