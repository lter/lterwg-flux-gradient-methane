import os,requests,rasterio,numpy as np,pandas as pd,datetime as dt,concurrent.futures as cf,json,re,time
from rasterio.warp import transform_geom
from rasterio.features import geometry_mask
from rasterio.windows import from_bounds
tok=open(os.path.expanduser('~/.secrets/edl')).read().strip()
os.environ.update(GDAL_HTTP_HEADERS='Authorization: Bearer '+tok,GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif',
  GDAL_HTTP_COOKIEFILE='/tmp/cj',GDAL_HTTP_COOKIEJAR='/tmp/cj',GDAL_HTTP_MAX_RETRY='3',GDAL_HTTP_RETRY_DELAY='2',CURL_CA_BUNDLE=os.path.expanduser('~/.ccr/ca-bundle.crt'))
fc=json.load(open('tower_buffers_1100m.geojson'))
sites=pd.read_csv('/home/claude/site/site_classes.csv')[['SITE_ID','lat','lon']].set_index('SITE_ID')
def cmr(short,lon,lat,months=(6,7,8),years=range(2019,2025)):
    out=[]
    for y in years:
        p=1
        while True:
            r=requests.get('https://cmr.earthdata.nasa.gov/search/granules.json',params={'short_name':short,'version':'002','point':f'{lon},{lat}',
              'temporal':f'{y}-{months[0]:02d}-01T00:00:00Z,{y}-{months[-1]:02d}-31T23:59:59Z','page_size':2000,'page_num':p},timeout=90)
            e=r.json()['feed']['entry']; out+=e
            if len(e)<2000: break
            p+=1
    return out
def tif(e,suffix):
    for l in e['links']:
        if l['href'].startswith('https') and l['href'].endswith(suffix): return l['href']
def key(e):
    m=re.search(r'_(\d{5}_\d{3})_(\w{5})_(\d{8}T\d{6})',e['title']); return m.groups() if m else None
import threading
_tl=threading.local()
def sess():
    if not hasattr(_tl,'s'):
        _tl.s=requests.Session(); _tl.s.headers['Authorization']='Bearer '+tok
    return _tl.s
from rasterio.io import MemoryFile
def read(url,geom):
    for i in range(3):
        try:
            b=sess().get(url,timeout=120); b.raise_for_status(); break
        except Exception as ex:
            if i==2: raise
            time.sleep(3)
    with MemoryFile(b.content) as mf, mf.open() as ds:
        g=transform_geom('EPSG:4326',ds.crs,geom)
        xs=[c[0] for c in g['coordinates'][0]]; ys=[c[1] for c in g['coordinates'][0]]
        w=from_bounds(min(xs),min(ys),max(xs),max(ys),ds.transform).round_offsets().round_lengths()
        a=ds.read(1,window=w,boundless=True,fill_value=0).astype(float)
        m=geometry_mask([g],out_shape=a.shape,transform=ds.window_transform(w),invert=True)
        nd=ds.nodata
    if nd is not None: a[a==nd]=np.nan
    a[~m]=np.nan; return a
def site(f):
    sid=f['properties']['SITE_ID']; lat,lon=sites.loc[sid,['lat','lon']]; geom=f['geometry']
    try:
        L=cmr('ECO_L2T_LSTE',lon,lat); J={key(e):e for e in cmr('ECO_L3T_JET',lon,lat) if key(e)}
    except Exception as ex: print(sid,'cmr fail',ex,flush=True); return []
    cand=[]
    for e in L:
        k=key(e)
        if not k: continue
        t=dt.datetime.strptime(k[2],'%Y%m%dT%H%M%S'); loc=(t.hour+t.minute/60+lon/15)%24
        if 10<=loc<=15.5: cand.append((t,k,e))
    rng=np.random.default_rng(0); rng.shuffle(cand)
    rows=[]
    for t,k,e in cand:
        if len(rows)>=40: break
        try:
            cl=read(tif(e,'_cloud.tif'),geom); valid=np.isfinite(cl)
            if valid.sum()<300 or np.nanmean(cl[valid]>0)>0.05: continue
            lst=read(tif(e,'_LST.tif'),geom); wt=read(tif(e,'_water.tif'),geom)
            lst[(cl>0)|~np.isfinite(lst)|(lst<200)]=np.nan
            v=lst[np.isfinite(lst)]
            if v.size<300: continue
            med=np.median(v)
            r=dict(SITE_ID=sid,time=t,n_px=v.size,LST_mean=v.mean(),LST_sd=v.std(),LST_iqr=np.subtract(*np.percentile(v,[75,25])),
                   cool2K=np.mean(v<med-2),cool4K=np.mean(v<med-4),water=np.nanmean(wt[np.isfinite(wt)]>0))
            je=J.get(k)
            if je and tif(je,'_ETdaily.tif'):
                et=read(tif(je,'_ETdaily.tif'),geom); et=et[np.isfinite(et)&(et>=0)]
                if et.size>300: r.update(ET_mean=et.mean(),ET_cv=et.std()/max(et.mean(),1e-6),ET_p90_p10=np.percentile(et,90)-np.percentile(et,10))
            rows.append(r)
        except Exception as ex: continue
    print(sid,len(cand),'cand',len(rows),'clear',flush=True); return rows
done=set()
if os.path.exists('eco_scenes.csv'): done=set(pd.read_csv('eco_scenes.csv').SITE_ID)
feats=[f for f in fc['features'] if f['properties']['SITE_ID'] not in done]
with cf.ThreadPoolExecutor(12) as ex:
    for rows in ex.map(site,feats):
        if rows: pd.DataFrame(rows).to_csv('eco_scenes.csv',mode='a',header=not os.path.exists('eco_scenes.csv'),index=False)
print('done',flush=True)
