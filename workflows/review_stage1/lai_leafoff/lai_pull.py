import pystac_client, planetary_computer as pc, rasterio, numpy as np, pandas as pd, os, time, concurrent.futures as cf
from rasterio.warp import transform
from rasterio.windows import Window
os.environ['CURL_CA_BUNDLE']=os.path.expanduser('~/.ccr/ca-bundle.crt')
cat=pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1",modifier=pc.sign_inplace)
s=pd.read_csv('/home/claude/site/site_classes.csv')[['SITE_ID','lat','lon']]
def one(r):
    for i in range(4):
        try: items=list(cat.search(collections=['modis-15A2H-061'],intersects={'type':'Point','coordinates':[r.lon,r.lat]},datetime='2019-01-01/2020-12-31').items()); break
        except Exception: time.sleep(10); items=[]
    out=[]
    for it in items:
        if not it.id.startswith('MCD'): continue
        try:
            with rasterio.open(it.assets['Lai_500m'].href) as ds:
                x,y=transform('EPSG:4326',ds.crs,[r.lon],[r.lat]); row,col=ds.index(x[0],y[0])
                a=ds.read(1,window=Window(col-1,row-1,3,3)).astype(float); a[a>100]=np.nan
                import datetime as dt; a_=it.id.split('.')[1]; d_=dt.date(int(a_[1:5]),1,1)+dt.timedelta(int(a_[5:])-1)
                out.append((d_,np.nanmean(a)*0.1 if np.isfinite(a).any() else np.nan))
        except Exception: pass
    print(r.SITE_ID,len(out),flush=True)
    return pd.DataFrame(out,columns=['date','LAI']).assign(SITE_ID=r.SITE_ID)
with cf.ThreadPoolExecutor(16) as ex: res=list(ex.map(one,s.itertuples()))
pd.concat(res).to_csv('site_lai_8day.csv',index=False); print('done')
