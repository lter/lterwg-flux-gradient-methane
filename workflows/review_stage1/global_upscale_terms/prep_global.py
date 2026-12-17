import rasterio,numpy as np,pandas as pd,os,sys,time,concurrent.futures as cf
from rasterio.windows import from_bounds
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif',GDAL_HTTP_MAX_RETRY='4',GDAL_HTTP_RETRY_DELAY='2',CURL_CA_BUNDLE=os.path.expanduser('~/.ccr/ca-bundle.crt'))
step=sys.argv[1]
g=pd.read_csv('/home/claude/gw/domain_sample_lc.csv')
g=g[g.lc.isin([10,20,30,100])].reset_index(drop=True)
if step=='wc':
    def run(t):
        d=g[g.tile==t]; f=f'/vsicurl/http://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif'; out={}
        try:
            with rasterio.open(f) as ds:
                for i,r in d.iterrows():
                    dl=1/111.32; dn=dl/np.cos(np.radians(r.lat))
                    w=from_bounds(r.lon-dn,r.lat-dl,r.lon+dn,r.lat+dl,ds.transform).round_offsets().round_lengths()
                    a=ds.read(1,window=w)
                    yy,xx=np.mgrid[0:a.shape[0],0:a.shape[1]]; cy,cx=(a.shape[0]-1)/2,(a.shape[1]-1)/2
                    m=((yy-cy)/max(cy,1))**2+((xx-cx)/max(cx,1))**2<=1
                    v=a[m]; v=v[v>0]
                    out[i]=dict(wet_land=np.isin(v,[80,90,95]).mean() if v.size else np.nan,wetland_only=np.isin(v,[90,95]).mean() if v.size else np.nan)
        except Exception as e: print('fail',t,e,flush=True)
        return out
    res={}
    with cf.ThreadPoolExecutor(16) as ex:
        for k,o in enumerate(ex.map(run,g.tile.unique())):
            res.update(o)
            if k%50==0: print('tiles',k,flush=True)
    pd.DataFrame.from_dict(res,orient='index').to_csv('glob_worldcover1km.csv'); print('done wc',flush=True)
if step=='lai':
    import pystac_client,planetary_computer as pc
    from rasterio.warp import transform
    cat=pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1",modifier=pc.sign_inplace)
    R=6371007.181; T=1111950.5197
    x=R*np.radians(g.lon)*np.cos(np.radians(g.lat)); y=R*np.radians(g.lat)
    g['h']=np.floor((x+20015109.354)/T).astype(int); g['v']=np.floor((10007554.677-y)/T).astype(int)
    jobs=[(hv,m) for hv in g.groupby(['h','v']).groups for m in range(1,13)]
    def run(job):
        (h,v),m=job; d=g[(g.h==h)&(g.v==v)]; r0=d.iloc[0]
        for i in range(4):
            try:
                its=[it for it in cat.search(collections=['modis-15A2H-061'],intersects={'type':'Point','coordinates':[r0.lon,r0.lat]},datetime=f'2020-{m:02d}-09/2020-{m:02d}-20').items() if it.id.startswith('MCD') and f'h{h:02d}v{v:02d}' in it.id]
                break
            except Exception: time.sleep(5); its=[]
        if not its: return {}
        out={}
        try:
            with rasterio.open(its[0].assets['Lai_500m'].href) as ds:
                xs,ys=transform('EPSG:4326',ds.crs,list(d.lon),list(d.lat))
                for i,xx,yy in zip(d.index,xs,ys):
                    row,col=ds.index(xx,yy); a=ds.read(1,window=((row-1,row+2),(col-1,col+2)),boundless=True,fill_value=255).astype(float)
                    veg=a[a<=100]; out[(i,m)]=veg.mean()*0.1 if veg.size else 0.0
        except Exception as e: pass
        return out
    res={}
    with cf.ThreadPoolExecutor(16) as ex:
        for k,o in enumerate(ex.map(run,jobs)):
            res.update(o)
            if k%300==0: print('jobs',k,'of',len(jobs),flush=True)
    s=pd.Series(res); s.index=pd.MultiIndex.from_tuples(s.index,names=['i','month']); s.rename('LAI').reset_index().to_csv('glob_lai_monthly.csv',index=False); print('done lai',flush=True)
