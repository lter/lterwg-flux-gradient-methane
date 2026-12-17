import numpy as np,pandas as pd,rasterio,os,warnings; warnings.filterwarnings('ignore')
os.chdir('/home/claude/glob_memo')
exec(open('upscale.py').read().split("rows=[]")[0])
F=pd.read_csv('global_points_terms_wad2m.csv')[['Fw_mean']].values[:,0]; uf=1-F
g['wet_ex']=np.maximum(0,g.wet_land.values-F); g['wet_land']=g.wet_ex
W,V=terms(p0); g['Wt']=W*uf*conv; g['Vt']=V*uf*conv; g['St']=g.S.values*uf*conv; g['A']=uf*a_pt_eff/1e12
# tower predictors
m=pd.read_pickle('/home/claude/enh_memo/monthly.pkl')
t=m.groupby('SITE_ID').agg(wet_land=('wet_land','first'),reach=('reach','first'),LAIrel_mean=('LAI_rel','mean'),method=('method','first')).reset_index()
s=pd.read_csv('/home/claude/site/site_classes.csv')[['SITE_ID','lat','lon']]; t=t.merge(s,on='SITE_ID')
Tm=[]
for k in range(1,13):
    with rasterio.open(f'/home/claude/wc/wc2.1_10m_tavg_{k:02d}.tif') as r: Tm.append([v[0] for v in r.sample(zip(t.lon,t.lat))])
t['frac_frozen']=(np.array(Tm).T<0).mean(1)
with rasterio.open('/home/claude/wc/wc2.1_10m_bio_1.tif') as r: t['MAT']=[v[0] for v in r.sample(zip(t.lon,t.lat))]
with rasterio.open('/home/claude/wc/wc2.1_10m_bio_12.tif') as r: t['lMAP']=np.log10([max(v[0],10) for v in r.sample(zip(t.lon,t.lat))])
t['wet_land']=t.wet_land.clip(0,1)
def aoa(T,G,cols):
    T=T.dropna(subset=cols); print('towers used',len(T),'NaN in global',G[cols].isna().sum().to_dict())
    X=T[cols].values; mu,sd=X.mean(0),X.std(0); Xs=(X-mu)/sd; Gs=(G[cols].values-mu)/sd
    D=np.sqrt(((Xs[:,None]-Xs[None])**2).sum(-1)); np.fill_diagonal(D,np.inf); thr=np.percentile(D.min(1),95)
    dg=np.array([np.sqrt(((Xs-v)**2).sum(1)).min() for v in Gs]); return np.nan_to_num(dg,nan=np.inf)<=thr
MODEL=['wet_land','reach','LAIrel_mean','frac_frozen','MAT','lMAP']
g['aoa_model_all']=aoa(t,g,MODEL)
g['aoa_model_neon']=aoa(t[t.method=='GF'],g,MODEL)
print('share of upland area: site domain (4 vars, all towers) %.2f | model-predictor AOA all towers %.2f | NEON only %.2f'%(
   (g.A*g.inside).sum()/g.A.sum(),(g.A*g.aoa_model_all).sum()/g.A.sum(),(g.A*g.aoa_model_neon).sum()/g.A.sum()))
# continents (bounding-box rule)
def cont(la,lo):
    if lo<-25: return 'North America' if la>=13 else 'South America'
    if la<-10 and lo>=110: return 'Oceania'
    if lo>=-25 and lo<60 and la<35 and not (la>12 and lo>35): return 'Africa'
    if lo<60 and la>=35 and lo>=-25: return 'Europe'
    return 'Asia'
g['continent']=[cont(a,b) for a,b in zip(g.lat,g.lon)]
g['net']=g.St+g.Wt+g.Vt
rows=[]
for (c,e),x in g.groupby(['continent','grp']):
    for lab,mk in [('inside',x.aoa_model_all),('outside',~x.aoa_model_all)]:
        y=x[mk]; rows.append(dict(continent=c,ecosystem=e,aoa=lab,area_Mkm2=y.A.sum(),soil=y.St.sum(),hotspots=y.Wt.sum(),veg=y.Vt.sum(),net=y.net.sum()))
R=pd.DataFrame(rows); R.to_csv('/home/claude/rem/continent_ecosystem_aoa.csv',index=False)
P=R.pivot_table(index=['continent','ecosystem'],columns='aoa',values=['area_Mkm2','net'],aggfunc='sum').round(1)
pd.set_option('display.width',250); print(P.to_string())
tot=R.groupby('aoa')[['area_Mkm2','soil','hotspots','veg','net']].sum().round(1); print(tot); print(R.groupby('continent')[['area_Mkm2','net']].sum().round(1))
print('share of net from outside AOA: %.2f'%(R[R.aoa=='outside'].net.sum()/R.net.sum()))
g[['lat','lon','grp','continent','inside','aoa_model_all','aoa_model_neon','A','St','Wt','Vt','net']].to_csv('/home/claude/rem/global_points_aoa.csv',index=False)
