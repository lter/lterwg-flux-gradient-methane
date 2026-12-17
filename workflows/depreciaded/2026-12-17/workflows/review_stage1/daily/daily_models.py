import pandas as pd,numpy as np,sys,time
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
A=pd.read_pickle('alldays.pkl').merge(pd.read_csv('/home/claude/nd/site_groups_25km.csv')[['SITE_ID','group']],on='SITE_ID')
ANOM=['VSWC_anom','VSWC_deep_anom','Tair_anom','Tsoil_anom','VSWC_z','VSWC_deep_z','Tair_z','Tsoil_z','sin_doy','cos_doy']
WT=['log_wtd','log_root','log_gap_ratio']
def rf(n=150): return RandomForestClassifier(n_estimators=n,min_samples_leaf=30,max_depth=10,max_samples=0.5,class_weight='balanced',n_jobs=-1,random_state=1)
def loso(d,feats,y=None,n=150,predict_all=None):
    d=d.reset_index(drop=True); y=d.src.astype(int).values if y is None else y; s=d.group.values
    X=d[feats].values; w=1/d.groupby('SITE_ID').SITE_ID.transform('size').values; w=w/w.mean()
    p=np.zeros(len(d)); pa=None if predict_all is None else np.full(len(predict_all),np.nan)
    for st in np.unique(s):
        te=s==st; m=rf(n).fit(X[~te],y[~te],sample_weight=w[~te]); p[te]=m.predict_proba(X[te])[:,1]
        if predict_all is not None:
            k=(predict_all.group==st).values
            if k.any(): pa[k]=m.predict_proba(predict_all.loc[k,feats].values)[:,1]
    return p,pa
def metrics(d,p,y=None):
    d=d.reset_index(drop=True); y=d.src.astype(int).values if y is None else y; c=d.confident.values; s=d.SITE_ID.values
    out=dict(AUC=roc_auc_score(y,p),AUC_conf=roc_auc_score(y[c],p[c]))
    for mm in ['GF','EC']:
        k=(d.method==mm).values
        if k.sum() and len(set(y[k]))==2: out['AUC_'+mm]=roc_auc_score(y[k],p[k]); out['AUCconf_'+mm]=roc_auc_score(y[k&c],p[k&c])
    gs=pd.DataFrame({'s':s,'y':y,'p':p}).groupby('s').mean(); out['site_r']=np.corrcoef(gs.y,gs.p)[0,1]
    df=pd.DataFrame({'s':s,'y':y,'p':p})
    out['within_site_AUC']=np.median([roc_auc_score(g.y,g.p) for _,g in df.groupby('s') if g.y.sum()>=20 and (1-g.y).sum()>=20])
    return out
