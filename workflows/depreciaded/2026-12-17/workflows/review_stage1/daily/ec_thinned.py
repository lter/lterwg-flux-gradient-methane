import warnings; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
rng=np.random.default_rng(3)
d=pd.read_pickle('/home/claude/ec/ec_full.pkl'); d=d[d.obs].copy(); d['day']=pd.to_datetime(d.lst.dt.date)
d['fx']=d.FCH4_mgC_30min; d['isday']=d.SW>0
A=pd.read_pickle('alldays.pkl'); A=A[(A.method=='EC')&A.obs_day]
d=d.merge(A[['SITE_ID','day']],on=['SITE_ID','day'])
d['r']=rng.random(len(d))*np.where(d.isday,1/0.64,1/0.36)   # weight draw so ~64% daytime
th=d.sort_values('r').groupby(['SITE_ID','day']).head(7)
t=th.groupby(['SITE_ID','day']).agg(flux7=('fx','mean'),sd7=('fx','std'),n7=('fx','size'),dayfrac=('isday','mean')).reset_index()
print('daytime frac',t.dayfrac.mean().round(2))
E=A.merge(t,on=['SITE_ID','day'])
E['src7']=E.flux7>0; E['conf7']=E.flux7.abs()>2*E.sd7/np.sqrt(E.n7)
print('sign agreement full vs thinned',(E.src7==E.src).mean().round(3),' sink share full',(~E.src).mean().round(3),'thinned',(~E.src7).mean().round(3))
ANOM=['VSWC_anom','VSWC_deep_anom','Tair_anom','Tsoil_anom','VSWC_z','VSWC_deep_z','Tair_z','Tsoil_z']
drv=['Tair','Tsoil','VSWC','VSWC_deep','VPD','SW','precip','P3','P7','P30','dVSWC3','T7','sin_doy','cos_doy']+ANOM
E=E.dropna(subset=drv)
rows=[]
for st,g in E.groupby('SITE_ID'):
    for lab,ycol,ccol in [('full','src','confident'),('thinned7','src7','conf7')]:
        y=g[ycol].astype(int).values
        if y.sum()<20 or (1-y).sum()<20: continue
        yrs=g.Year.values; blocks=yrs if len(np.unique(yrs))>=3 else pd.qcut(np.arange(len(g)),4,labels=False)
        p=np.full(len(g),np.nan); X=g[drv].values
        for b in np.unique(blocks):
            te=blocks==b
            if y[~te].min()==y[~te].max(): continue
            p[te]=RandomForestClassifier(n_estimators=200,min_samples_leaf=10,max_depth=8,class_weight='balanced',n_jobs=1,random_state=1).fit(X[~te],y[~te]).predict_proba(X[te])[:,1]
        k=~np.isnan(p); c=g[ccol].values[k]
        if len(set(y[k]))<2: continue
        rows.append(dict(SITE_ID=st,sampling=lab,AUC=roc_auc_score(y[k],p[k]),AUC_conf=roc_auc_score(y[k][c],p[k][c]) if len(set(y[k][c]))==2 else np.nan))
r=pd.DataFrame(rows); r.round(3).to_csv('ec_thinned_within_site.csv',index=False)
print(r.groupby('sampling').agg(sites=('SITE_ID','size'),median_AUC=('AUC','median'),median_AUC_conf=('AUC_conf','median')).round(2))
