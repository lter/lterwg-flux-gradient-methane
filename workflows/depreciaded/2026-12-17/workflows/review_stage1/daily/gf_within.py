import warnings; warnings.filterwarnings('ignore')
exec(open('/home/claude/nd/daily_models.py').read())
from sklearn.ensemble import RandomForestClassifier
O=A[A.obs_day&A[ANOM].notna().all(axis=1)].reset_index(drop=True)
drv=['Tair','Tsoil','VSWC','VSWC_deep','VPD','SW','precip','P3','P7','P30','dVSWC3','T7','sin_doy','cos_doy']+ANOM[:8]
O=O.dropna(subset=drv).reset_index(drop=True)
rows=[]
for (meth,st),g in O.groupby(['method','SITE_ID']):
    y=g.src.astype(int).values
    if y.sum()<20 or (1-y).sum()<20: continue
    yrs=g.Year.values; blocks=yrs if len(np.unique(yrs))>=3 else pd.qcut(np.arange(len(g)),4,labels=False)
    p=np.full(len(g),np.nan); X=g[drv].values
    for b in np.unique(blocks):
        te=blocks==b
        if y[~te].min()==y[~te].max(): continue
        p[te]=RandomForestClassifier(n_estimators=200,min_samples_leaf=10,max_depth=8,class_weight='balanced',n_jobs=1,random_state=1).fit(X[~te],y[~te]).predict_proba(X[te])[:,1]
    k=~np.isnan(p)
    if len(set(y[k]))<2: continue
    c=g.confident.values[k]
    rows.append(dict(method=meth,SITE_ID=st,days=len(g),AUC=roc_auc_score(y[k],p[k]),AUC_conf=roc_auc_score(y[k][c],p[k][c]) if len(set(y[k][c]))==2 else np.nan))
r=pd.DataFrame(rows); r.round(3).to_csv('within_site_heldout_years_GF_EC.csv',index=False)
print(r.groupby('method').agg(sites=('SITE_ID','size'),median_AUC=('AUC','median'),median_AUC_conf=('AUC_conf','median'),frac_sites_gt_0p6=('AUC',lambda x:(x>0.6).mean())).round(2))
