import warnings; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
A=pd.read_pickle('daily_wetness.pkl').merge(pd.read_csv('/home/claude/nd/site_groups_25km.csv')[['SITE_ID','group']],on='SITE_ID')
R=pd.read_csv('site_rootzone_soil.csv'); A=A.merge(R[['SITE_ID','rz_clay','rz_sand','rz_bd','clay_contrast','rz_afp']],on='SITE_ID',how='left')
O=A[A.obs_day&A.flux.notna()&A.site_class.isin(['weak-sink-site','weak-source-site'])&A.day_class.isin(['weak-sink-day','weak-source-day'])].copy()
O['src']=(O.day_class=='weak-source-day').astype(int)
BASE=['VSWC_anom','VSWC_deep_anom','Tair_anom','Tsoil_anom','VSWC_z','VSWC_deep_z','Tair_z','Tsoil_z','sin_doy','cos_doy']
WET=['sat_rz','above_fc_rz','sat_deep','above_fc_deep','sat_rz_anom','sat_rz_mean7','sat_rz_mean14','days_above_fc_rz_14','sat_deep_anom']
SITE=['log_wtd','log_root','log_gap_ratio','rz_clay','rz_sand','rz_bd','clay_contrast','rz_afp']
res=[]
for lab,f in [('season + weather departures',BASE),('+ root-zone wetness',BASE+WET),('+ wetness + root/water table/soil',BASE+WET+SITE)]:
    d=O.dropna(subset=f).reset_index(drop=True); y=d.src.values; X=d[f].values; sw=1/d.groupby('SITE_ID').SITE_ID.transform('size').values; sw=sw/sw.mean(); p=np.zeros(len(d))
    for g in d.group.unique():
        te=(d.group==g).values
        p[te]=RandomForestClassifier(n_estimators=200,min_samples_leaf=30,max_depth=10,max_samples=0.5,class_weight='balanced',n_jobs=-1,random_state=1).fit(X[~te],y[~te],sample_weight=sw[~te]).predict_proba(X[te])[:,1]
    s=d.assign(p=p).groupby(['SITE_ID','site_class','method']).agg(share=('src','mean'),pshare=('p','mean')).reset_index()
    r=dict(features=lab,days=len(d),sites=d.SITE_ID.nunique(),AUC_days=roc_auc_score(y,p),AUC_days_GF=roc_auc_score(y[d.method=='GF'],p[d.method=='GF']),AUC_days_EC=roc_auc_score(y[d.method=='EC'],p[d.method=='EC']),
           site_r_share=np.corrcoef(s.share,s.pshare)[0,1],AUC_weak_source_site=roc_auc_score((s.site_class=='weak-source-site').astype(int),s.pshare))
    res.append(r); print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},flush=True)
pd.DataFrame(res).round(3).to_csv('daily_weak_loso.csv',index=False)
# decomposition: within-site AUC of LOSO predictions
for lab,f in [('season + weather departures',BASE),('+ root-zone wetness',BASE+WET),('+ wetness + root/water table/soil',BASE+WET+SITE)]:
    d=O.dropna(subset=f).reset_index(drop=True); y=d.src.values; X=d[f].values; sw=1/d.groupby('SITE_ID').SITE_ID.transform('size').values; sw=sw/sw.mean(); p=np.zeros(len(d))
    for g in d.group.unique():
        te=(d.group==g).values
        p[te]=RandomForestClassifier(n_estimators=200,min_samples_leaf=30,max_depth=10,max_samples=0.5,class_weight='balanced',n_jobs=-1,random_state=1).fit(X[~te],y[~te],sample_weight=sw[~te]).predict_proba(X[te])[:,1]
    d['p']=p
    w=pd.DataFrame([dict(SITE_ID=s,method=g.method.iloc[0],auc=roc_auc_score(g.src,g.p)) for s,g in d.groupby('SITE_ID') if g.src.sum()>=15 and (1-g.src).sum()>=15])
    # between-site: replace p by site mean
    pb=d.groupby('SITE_ID').p.transform('mean')
    print(lab,'| within-site median AUC',round(w.auc.median(),3),w.groupby('method').auc.median().round(3).to_dict(),'| AUC using only site-mean prediction',round(roc_auc_score(y,pb),3),
          '| EC site-mean-only AUC',round(roc_auc_score(y[d.method=='EC'],pb[d.method=='EC']),3),flush=True)
    if 'soil' in lab: d.to_csv('daily_weak_loso_predictions.csv.gz',index=False)
