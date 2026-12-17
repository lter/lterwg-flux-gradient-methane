import rasterio, numpy as np, pandas as pd, concurrent.futures as cf, os
from rasterio.warp import transform
from rasterio.windows import Window
os.environ.update(GDAL_DISABLE_READDIR_ON_OPEN='EMPTY_DIR',CPL_VSIL_CURL_ALLOWED_EXTENSIONS='.tif,.vrt',GDAL_HTTP_MAX_RETRY='4',GDAL_HTTP_RETRY_DELAY='2')
s=pd.read_csv('site_classes.csv')
SG='/vsicurl/https://files.isric.org/soilgrids/latest/data'
props=['clay','sand','bdod','soc','nitrogen','phh2o','cec']; depths=['0-5cm','15-30cm','60-100cm']
def sg(prop,depth):
    f=f'{SG}/{prop}/{prop}_{depth}_mean.vrt'
    try:
        with rasterio.open(f) as r:
            xs,ys=transform('EPSG:4326',r.crs,s.lon.tolist(),s.lat.tolist())
            v=np.array([a[0] for a in r.sample(zip(xs,ys))],float); v[v==r.nodata]=np.nan
        return f'{prop}_{depth}',v
    except Exception as e: print('fail',prop,depth,e,flush=True); return f'{prop}_{depth}',np.full(len(s),np.nan)
out={}
with cf.ThreadPoolExecutor(6) as ex:
    for k,v in ex.map(lambda a:sg(*a),[(p,d) for p in props for d in depths]): out[k]=v
try:
    with rasterio.open(f'{SG}/wrb/MostProbable.vrt') as r:
        xs,ys=transform('EPSG:4326',r.crs,s.lon.tolist(),s.lat.tolist()); out['wrb_code']=[a[0] for a in r.sample(zip(xs,ys))]
except Exception as e: print('wrb fail',e)
soil=pd.concat([s[['SITE_ID']],pd.DataFrame(out)],axis=1); soil.to_csv('site_soilgrids.csv',index=False); print('soilgrids done',flush=True)
# ESA WorldCover fractions
CL={10:'tree',20:'shrub',30:'grass',40:'crop',50:'built',60:'bare',70:'snow',80:'water',90:'herb_wetland',95:'mangrove',100:'moss'}
def tile(lat,lon):
    la=int(np.floor(lat/3)*3); lo=int(np.floor(lon/3)*3)
    return f"{'N' if la>=0 else 'S'}{abs(la):02d}{'E' if lo>=0 else 'W'}{abs(lo):03d}"
def lc(r):
    f=f'/vsicurl/http://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{tile(r.lat,r.lon)}_Map.tif'
    res={'SITE_ID':r.SITE_ID}
    try:
        with rasterio.open(f) as ds:
            row,col=ds.index(r.lon,r.lat); h=int(1100/(111320*abs(ds.res[0]))); w=int(1100/(111320*np.cos(np.radians(r.lat))*abs(ds.res[1])))
            a=ds.read(1,window=Window(col-w,row-h,2*w+1,2*h+1),boundless=True,fill_value=0)
            yy,xx=np.mgrid[-h:h+1,-w:w+1]; dist=np.sqrt((yy*111320*abs(ds.res[0]))**2+(xx*111320*np.cos(np.radians(r.lat))*abs(ds.res[1]))**2)
            for rad in [250,500,1000]:
                v=a[(dist<=rad)&(a>0)]
                for c,nm in CL.items(): res[f'{nm}_{rad}m']=(v==c).mean() if len(v) else np.nan
            v=a[a>0]; wet=np.isin(a,[80,90,95])
            res['dist_water_or_wetland_m']=dist[wet].min() if wet.any() else np.nan
    except Exception as e: res['err']=str(e)[:80]
    return res
with cf.ThreadPoolExecutor(6) as ex: L=pd.DataFrame(list(ex.map(lc,[r for r in s.itertuples()])))
L.to_csv('site_worldcover.csv',index=False); print('worldcover done', L.get('err',pd.Series()).notna().sum(),'errors',flush=True)
