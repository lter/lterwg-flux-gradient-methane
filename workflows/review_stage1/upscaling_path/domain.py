import rasterio, xarray as xr, numpy as np, pandas as pd
from rasterio.enums import Resampling
rng=np.random.default_rng(2)
# global land sample on the WorldClim 10' grid, area weighted
with rasterio.open('/home/claude/wc/wc2.1_10m_bio_1.tif') as r: mat=r.read(1).astype(float); mat[mat==r.nodata]=np.nan; T=r.transform
with rasterio.open('/home/claude/wc/wc2.1_10m_bio_12.tif') as r: mp=r.read(1).astype(float); mp[mp==r.nodata]=np.nan
rows,cols=np.where(np.isfinite(mat)&np.isfinite(mp)); lon,lat=rasterio.transform.xy(T,rows,cols); lon=np.array(lon); lat=np.array(lat)
k=(lat>-56)&(lat<75)&(mp[rows,cols]>=100)   # exclude Antarctica/high Arctic ice and hyper-arid (<100 mm) land
p=np.cos(np.radians(lat[k])); idx=rng.choice(k.sum(),40000,p=p/p.sum())
lon,lat,MAT,MAP=lon[k][idx],lat[k][idx],mat[rows[k][idx],cols[k][idx]],mp[rows[k][idx],cols[k][idx]]
with rasterio.open('MeanWaterTabelDepth_meter-from-land-surface.tif') as r:
    wtd=np.array([v[0] for v in r.sample(zip(lon,lat))],float); wtd[(wtd==r.nodata)|(wtd<=0)]=np.nan
z=xr.open_dataset('zroot_cwd80.nc').zroot_cwd80
root=z.sel(lat=xr.DataArray(lat),lon=xr.DataArray(lon),method='nearest').values/1000
G=pd.DataFrame(dict(lat=lat,lon=lon,MAT=MAT,lMAP=np.log10(MAP),lWTD=np.log10(wtd),lroot=np.log10(np.clip(root,0.01,None))))
S=pd.read_csv('/home/claude/modis/tower_vs_soilsink.csv')
S['lWTD']=np.log10(S.wtd_m); S['lroot']=np.log10(S.root_m.clip(lower=0.01))
out=[]
for lab,F in [('climate (MAT, MAP)',['MAT','lMAP']),('climate + water table + roots',['MAT','lMAP','lWTD','lroot'])]:
    s=S.dropna(subset=F); g=G.dropna(subset=F)
    X=s[F].values; mu,sd=X.mean(0),X.std(0); Xs=(X-mu)/sd; Gs=(g[F].values-mu)/sd
    D=np.sqrt(((Xs[:,None]-Xs[None])**2).sum(-1)); np.fill_diagonal(D,np.inf)
    thr=np.percentile(D.min(1),95)                     # Meyer & Pebesma-style dissimilarity threshold
    dg=np.array([np.sqrt(((Xs-gv)**2).sum(1)).min() for gv in Gs])
    g=g.assign(inside=dg<=thr)
    band=pd.cut(g.lat,[-56,-23.5,23.5,50,75],labels=['S mid-lat','tropics','N temperate','N boreal/arctic'])
    r=dict(predictors=lab,sites=len(s),share_land_inside=g.inside.mean())
    for b,gg in g.groupby(band,observed=True): r[f'inside_{b}']=gg.inside.mean(); r[f'landshare_{b}']=len(gg)/len(g)
    out.append(r); g.to_csv(f'domain_sample_{len(F)}.csv',index=False)
R=pd.DataFrame(out); print(R.round(2).T); R.round(3).to_csv('domain_summary.csv',index=False)
