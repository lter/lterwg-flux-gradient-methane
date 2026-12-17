import warnings; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from sklearn.ensemble import RandomForestRegressor
from scipy.stats import pearsonr,spearmanr
rng=np.random.default_rng(3)
A=pd.read_pickle('alldays.pkl')
grp=pd.read_csv('site_groups_25km.csv')[['SITE_ID','group']]
# monthly ERA5 drivers for every site-month (same source for GF and EC)
mon=A.groupby(['SITE_ID','method','Year','month']).agg(Tair=('Tair','mean'),Tsoil=('Tsoil','mean'),VSWC=('VSWC','mean'),VSWC_deep=('VSWC_deep','mean'),
    VPD=('VPD','mean'),SW=('SW','mean'),P=('precip','sum'),EcoType=('EcoType','first'),log_wtd=('log_wtd','first'),log_root=('log_root','first'),gap=('log_gap_ratio','first'),ndays=('day','size')).reset_index()
site=A.groupby('SITE_ID').agg(MAT=('Tair','mean'),Pday=('precip','mean'),VSWC_site=('VSWC','mean'),VSWCd_site=('VSWC_deep','mean')).reset_index(); site['MAP']=site.Pday*365.25
mon=mon.merge(site.drop(columns='Pday'),on='SITE_ID')
for v,s in [('Tair','MAT'),('VSWC','VSWC_site'),('VSWC_deep','VSWCd_site')]: mon[v+'_anom']=mon[v]-mon[s]
mon['sin_m']=np.sin(2*np.pi*mon.month/12); mon['cos_m']=np.cos(2*np.pi*mon.month/12)
mon['Eco']=mon.EcoType.map({'Forest':0,'Grassland':1,'Shrubland':2})
# targets: gap-filled monthly budgets (g C m-2 month) -> mean rate per day
n=pd.read_csv('/home/claude/fx/neon_month_sign.csv')[['SITE_ID','Year','month','g']].assign(method='GF')
e=pd.read_csv('/home/claude/ec/ec_monthly.csv'); e=e[e.month_observed_at_site&(e.f_obs>=0.10)][['SITE_ID','Year','month','g']].assign(method='EC')
y=pd.concat([n,e]); m=y.merge(mon,on=['SITE_ID','method','Year','month']).merge(grp,on='SITE_ID')
m['flux']=m.g*1000/m.ndays            # mg C m-2 d-1
m=m.dropna(subset=['log_wtd','Tair','VSWC']).reset_index(drop=True)
print('site-months',len(m),'sites',m.SITE_ID.nunique(),m.groupby('method').SITE_ID.nunique().to_dict())
CLIM=['Tair','Tsoil','VSWC','VSWC_deep','VPD','SW','P','MAT','MAP','Tair_anom','VSWC_anom','VSWC_deep_anom','sin_m','cos_m','Eco']
WT=['log_wtd','log_root','gap']
sw=1/m.groupby('SITE_ID').SITE_ID.transform('size').values; sw=sw/sw.mean()
S=0.5  # asinh scale, mg C m-2 d-1
def loso(d,feats,transform):
    X=d[feats].values; yy=np.arcsinh(d.flux.values/S) if transform else d.flux.values; p=np.zeros(len(d))
    for g in d.group.unique():
        te=(d.group==g).values
        mdl=RandomForestRegressor(n_estimators=300,min_samples_leaf=10,max_features=0.5,max_samples=0.7,n_jobs=-1,random_state=1).fit(X[~te],yy[~te],sample_weight=sw[~te])
        p[te]=mdl.predict(X[te])
    return S*np.sinh(p) if transform else p
def metrics(d,p):
    o=d.flux.values; out=dict(month_r=pearsonr(o,p)[0],month_rho=spearmanr(o,p)[0],RMSE=np.sqrt(np.mean((o-p)**2)),bias=np.mean(p-o))
    for mm in ['GF','EC']:
        k=(d.method==mm).values; out['month_r_'+mm]=pearsonr(o[k],p[k])[0]
    s=pd.DataFrame({'s':d.SITE_ID,'eco':d.EcoType,'o':o,'p':p}).groupby(['s','eco']).mean().reset_index()
    out['site_r']=pearsonr(s.o,s.p)[0]; out['site_rho']=spearmanr(s.o,s.p)[0]; out['site_sign_agree']=((s.o>0)==(s.p>0)).mean()
    out['n_sink_sites_obs']=int((s.o<0).sum()); out['n_sink_sites_pred']=int((s.p<0).sum())
    ws=d.assign(p=p).groupby('SITE_ID').apply(lambda g:pearsonr(g.flux,g.p)[0] if len(g)>=12 and g.p.std()>0 else np.nan)
    out['within_site_r_median']=np.nanmedian(ws)
    e=s.groupby('eco')[['o','p']].mean(); 
    for k,r in e.iterrows(): out[f'{k}_obs']=r.o; out[f'{k}_pred']=r.p
    return out,s
res=[]; sites={}
for lab,f,t in [('climate',CLIM,False),('climate + water table/root',CLIM+WT,False),('climate + water table/root, asinh target',CLIM+WT,True)]:
    p=loso(m,f,t); o,s=metrics(m,p); o=dict(model=lab,**o); res.append(o); sites[lab]=s; m['p_'+lab]=p
    print({k:(round(v,3) if isinstance(v,float) else v) for k,v in o.items()},flush=True)
pd.DataFrame(res).round(3).to_csv('onestep_results.csv',index=False); m.to_csv('onestep_monthly_predictions.csv',index=False)
sites['climate + water table/root'].round(3).to_csv('onestep_site_means.csv',index=False)
# null: shuffle WT/root among sites
attr=m.groupby('SITE_ID')[WT].first(); null=[]
for i in range(15):
    pm=attr.copy(); pm.index=rng.permutation(attr.index.values)
    d=m.drop(columns=WT).merge(pm,left_on='SITE_ID',right_index=True)
    sw=1/d.groupby('SITE_ID').SITE_ID.transform('size').values; sw=sw/sw.mean()
    o,_=metrics(d,loso(d,CLIM+WT,False)); null.append(o); print('null',i,round(o['month_r'],3),round(o['site_r'],3),round(o['site_rho'],3),flush=True)
pd.DataFrame(null).round(3).to_csv('onestep_null_wtroot.csv',index=False)
