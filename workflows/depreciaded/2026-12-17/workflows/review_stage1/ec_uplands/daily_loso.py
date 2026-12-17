import pandas as pd,numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
o=pd.read_csv('ec_daily_observed.csv.gz',parse_dates=['day'])
c=pd.read_csv('ec_site_climate.csv')[['SITE_ID','MAP','MAT','EcoType']]
o=o.merge(c,on='SITE_ID')
drv=['Tair','Tsoil','VSWC','VSWC_deep','VPD','SW','precip','P3','P7','P30','dVSWC3','T7','sin_doy','cos_doy']
anom=['VSWC_anom','VSWC_deep_anom','Tair_anom','Tsoil_anom','VSWC_z','VSWC_deep_z','Tair_z','Tsoil_z']
o=o.dropna(subset=drv+anom).reset_index(drop=True)
y=o.src.astype(int).values; s=o.SITE_ID.values; conf=o.confident.values
w=1/o.groupby('SITE_ID').SITE_ID.transform('size').values; w=w/w.mean()
def rf(): return RandomForestClassifier(n_estimators=300,min_samples_leaf=30,max_depth=10,max_samples=0.5,class_weight='balanced',n_jobs=-1,random_state=1)
def within(p,mask=None):
    df=pd.DataFrame({'s':s,'y':y,'p':p}); 
    if mask is not None: df=df[mask]
    a=[roc_auc_score(g.y,g.p) for _,g in df.groupby('s') if g.y.sum()>=20 and (1-g.y).sum()>=20]
    return np.median(a),len(a)
res=[]
for label,v in [('daily drivers + site climate',drv+['MAP','MAT']),('daily drivers + anomalies + site climate',drv+anom+['MAP','MAT']),('anomalies + season only',anom+['sin_doy','cos_doy'])]:
    X=pd.get_dummies(o[['EcoType']+v],columns=['EcoType']).astype(float).values; p=np.zeros(len(y))
    for st in np.unique(s):
        te=s==st; p[te]=rf().fit(X[~te],y[~te],sample_weight=w[~te]).predict_proba(X[te])[:,1]
    gs=pd.DataFrame({'s':s,'y':y,'p':p}).groupby('s').mean()
    wa,nw=within(p); wc,nc=within(p,conf)
    r=dict(test='LOSO (unseen site)',set=label,AUC_all=roc_auc_score(y,p),AUC_confident=roc_auc_score(y[conf],p[conf]),site_r=np.corrcoef(gs.y,gs.p)[0,1],within_site_AUC=wa,within_conf=wc,n_sites_within=nw)
    res.append(r); print({k:(round(x,3) if isinstance(x,float) else x) for k,x in r.items()},flush=True)
# within-site, temporally blocked CV (site is known): leave-one-year-out or 4 contiguous blocks
X=o[drv+anom].values; aucs=[]; aucs_c=[]
for st,g in o.groupby('SITE_ID'):
    if g.src.sum()<20 or (~g.src).sum()<20: continue
    idx=g.index.values; yrs=g.Year.values
    blocks=yrs if len(np.unique(yrs))>=3 else pd.qcut(np.arange(len(idx)),4,labels=False)
    p=np.full(len(idx),np.nan)
    for b in np.unique(blocks):
        te=blocks==b; tr=~te
        if y[idx[tr]].min()==y[idx[tr]].max(): continue
        m=RandomForestClassifier(n_estimators=300,min_samples_leaf=10,max_depth=8,class_weight='balanced',n_jobs=-1,random_state=1).fit(X[idx[tr]],y[idx[tr]])
        p[te]=m.predict_proba(X[idx[te]])[:,1]
    k=~np.isnan(p)
    if len(set(y[idx][k]))<2: continue
    a=roc_auc_score(y[idx][k],p[k]); cc=conf[idx][k]
    ac=roc_auc_score(y[idx][k][cc],p[k][cc]) if len(set(y[idx][k][cc]))==2 else np.nan
    aucs.append(dict(SITE_ID=st,days=len(idx),pct_src=g.src.mean(),AUC=a,AUC_conf=ac))
wd=pd.DataFrame(aucs); wd.round(3).to_csv('daily_within_site_blockcv.csv',index=False)
print(wd.round(2).to_string(index=False))
r=dict(test='within-site, held-out years',set='daily drivers + anomalies',within_site_AUC=wd.AUC.median(),within_conf=wd.AUC_conf.median(),n_sites_within=len(wd))
res.append(r); print(r)
pd.DataFrame(res).round(3).to_csv('daily_loso_results.csv',index=False)
