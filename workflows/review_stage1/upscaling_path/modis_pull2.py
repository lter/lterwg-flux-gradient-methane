import pystac_client, planetary_computer as pc, rasterio, numpy as np, pandas as pd, os, time
from rasterio.warp import transform
from rasterio.windows import Window
os.environ['CURL_CA_BUNDLE']=os.path.expanduser('~/.ccr/ca-bundle.crt')
cat=pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1",modifier=pc.sign_inplace)
s=pd.read_csv('/home/claude/site/site_classes.csv')[['SITE_ID','lat','lon']]
SPEC=[('modis-17A3HGF-061','Gpp_500m','GPP_gC',0.0001*1000),('modis-17A3HGF-061','Npp_500m','NPP_gC',0.0001*1000),('modis-16A3GF-061','ET_500m','ET_mm',0.1)]
import concurrent.futures as cf
done=set(pd.read_csv('site_modis_annual_part1.csv').SITE_ID)
def one(r):
    rec={'SITE_ID':r.SITE_ID}
    for coll,asset,name,scale in SPEC:
        vals=[]
        for i in range(4):
            try:
                items=list(cat.search(collections=[coll],intersects={'type':'Point','coordinates':[r.lon,r.lat]},datetime='2018-01-01/2022-12-31').items()); break
            except Exception as e: time.sleep(10)
        for it in items:
            if asset not in it.assets: continue
            try:
                with rasterio.open(it.assets[asset].href) as ds:
                    x,y=transform('EPSG:4326',ds.crs,[r.lon],[r.lat]); row,col=ds.index(x[0],y[0])
                    a=ds.read(1,window=Window(col-1,row-1,3,3)).astype(float); a[a>=32700]=np.nan
                    if np.isfinite(a).any(): vals.append(np.nanmean(a)*scale)
            except Exception as e: pass
        rec[name]=np.nanmean(vals) if vals else np.nan; rec[name+'_nyears']=len(vals)
    print(rec,flush=True); return rec
with cf.ThreadPoolExecutor(8) as ex: rows=list(ex.map(one,[r for r in s.itertuples() if r.SITE_ID not in done]))
pd.concat([pd.read_csv('site_modis_annual_part1.csv'),pd.DataFrame(rows)]).to_csv('site_modis_annual.csv',index=False)
print('done')
