import rasterio, xarray as xr, numpy as np, pandas as pd
from rasterio.enums import Resampling
rng=np.random.default_rng(1)
with rasterio.open('MeanWaterTabelDepth_meter-from-land-surface.tif') as r:
    w=r.read(1,out_shape=(r.height//2,r.width//2),resampling=Resampling.nearest).astype(float); nod=r.nodata
    T=r.transform*r.transform.scale(2,2)
w[w==nod]=np.nan; w[w<=0]=np.nan
rows,cols=np.where(np.isfinite(w)); lon,lat=rasterio.transform.xy(T,rows,cols); lon=np.array(lon); lat=np.array(lat)
k=(lat>-56)&(lat<84); rows,cols,lon,lat=rows[k],cols[k],lon[k],lat[k]
# area-weighted sample
p=np.cos(np.radians(lat)); idx=rng.choice(len(lat),60000,p=p/p.sum())
lon,lat,wt=lon[idx],lat[idx],w[rows[idx],cols[idx]]
z=xr.open_dataset('zroot_cwd80.nc').zroot_cwd80
root=z.sel(lat=xr.DataArray(lat),lon=xr.DataArray(lon),method='nearest').values/1000
g=pd.DataFrame(dict(lat=lat,lon=lon,log_wtd=np.log10(wt),log_root=np.log10(root))).replace([np.inf,-np.inf],np.nan).dropna()
s=pd.read_csv('/home/claude/nd/site_mean_model_data.csv')
print('global land sample',len(g),' sites',len(s))
q=[.05,.25,.5,.75,.95]
print(pd.DataFrame({'global_wtd_m':10**g.log_wtd.quantile(q).values,'sites_wtd_m':10**s.log_wtd.quantile(q).values,'global_root_m':10**g.log_root.quantile(q).values,'sites_root_m':10**s.log_root.quantile(q).values},index=q).round(2))
print('lat bands (share global land vs share sites):')
b=[-60,-23.5,23.5,50,66,90]; print(pd.DataFrame({'global':pd.cut(g.lat,b).value_counts(normalize=True).sort_index().round(2),
      'sites':pd.cut(pd.read_csv('/home/claude/nd/site_groups_25km.csv').set_index('SITE_ID').loc[s.SITE_ID].lat,b).value_counts(normalize=True).sort_index().round(2)}))
# area of applicability in standardized (log_wtd, log_root) space
X=s[['log_wtd','log_root']].values; mu,sd=X.mean(0),X.std(0); Xs=(X-mu)/sd; G=(g[['log_wtd','log_root']].values-mu)/sd
D=np.sqrt(((Xs[:,None]-Xs[None])**2).sum(-1)); np.fill_diagonal(D,np.inf); nn=D.min(1); thr=np.percentile(nn,95)
dg=np.sqrt(((G[:,None]-Xs[None])**2).sum(-1)).min(1)
print('share of global land within site coverage (nearest-site distance <= 95th pct of site spacing): %.2f'%(dg<=thr).mean())
# density-ratio reweighting of site mean flux
from sklearn.linear_model import LogisticRegression
Z=np.vstack([Xs,G]); yv=np.r_[np.zeros(len(Xs)),np.ones(len(G))]
F=np.c_[Z,Z**2,Z[:,0]*Z[:,1]]
lr=LogisticRegression(C=1.0,max_iter=2000).fit(F,yv,sample_weight=np.r_[np.full(len(Xs),len(G)/len(Xs)),np.ones(len(G))])
pp=lr.predict_proba(F[:len(Xs)])[:,1]; wts=pp/(1-pp); wts=np.minimum(wts,np.percentile(wts,95)); wts=wts/wts.sum()
ess=1/np.sum(wts**2)
print('site mean flux gC/m2/yr  unweighted %.2f  reweighted to global WT/root %.2f  (effective n %.1f of %d)'%(s.gC.mean(),np.sum(wts*s.gC),ess,len(s)))
print('median unweighted %.2f'%s.gC.median())
s.assign(w_global=wts).to_csv('/home/claude/nd/site_global_reweight.csv',index=False)
