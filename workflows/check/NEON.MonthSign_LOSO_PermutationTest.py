exec(open('workflows/check/NEON.MonthSign_LOSO_SitePredictors.py').read().split("res=[]")[0])
from sklearn.ensemble import RandomForestClassifier
v=clim+soilv+vegv+strv
attrs=soilv+vegv+strv
site_attr=m.groupby('SITE_ID')[attrs].first()
rng=np.random.default_rng(7); out=[]
def loso_auc(mm):
    X=pd.get_dummies(mm[['EcoType']+v],columns=['EcoType']).astype(float); X=X.fillna(X.median()).values
    p=np.zeros(len(y))
    for s in np.unique(sites):
        te=sites==s; p[te]=RandomForestClassifier(n_estimators=150,min_samples_leaf=20,max_depth=8,max_samples=0.7,class_weight='balanced',n_jobs=-1,random_state=1).fit(X[~te],y[~te]).predict_proba(X[te])[:,1]
    return roc_auc_score(y,p)
for i in range(12):
    perm=site_attr.copy(); perm.index=rng.permutation(perm.index.values)
    mm=m.drop(columns=attrs).merge(perm,left_on='SITE_ID',right_index=True,how='left')
    out.append(loso_auc(mm)); print(i,round(out[-1],3),flush=True)
print("perm AUC mean %.3f max %.3f"%(np.mean(out),np.max(out)))
