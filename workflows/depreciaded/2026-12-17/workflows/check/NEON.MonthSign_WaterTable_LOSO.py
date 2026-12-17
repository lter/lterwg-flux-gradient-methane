import pandas as pd,numpy as np, sys
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, balanced_accuracy_score
m=pd.read_csv('neon_month_sign.csv')
a=pd.read_csv('NEON_scale_annual_budget_summary.csv')[['SITE_ID','MAP','MAT']].drop_duplicates('SITE_ID')
g=pd.read_csv('site_gw_root.csv').rename(columns={'Site':'SITE_ID'})
g['root_m']=g.root_depth_m/1000; g['log_wtd']=np.log10(g.wtd_m); g['log_root']=np.log10(g.root_m); g['log_ratio']=np.log10(g.wtd_m/g.root_m)
m=m.merge(a,on='SITE_ID').merge(g[['SITE_ID','log_wtd','log_root','log_ratio']],on='SITE_ID',how='left')
m['AI']=np.where(m.MAT>-9,m.MAP/(m.MAT+10),np.nan)
m=m[np.isfinite(m.AI)&(m.AI>=15)&np.isfinite(m['T'])&np.isfinite(m.V)].copy()
y=m.src.astype(int).values; sites=m.SITE_ID.values
print("months",len(m),"sites",len(set(sites)))
clim=['T','V','MAP','MAT','AI']; gw=['log_wtd','log_root','log_ratio']
def rf(n=400): return RandomForestClassifier(n_estimators=n,min_samples_leaf=20,max_depth=8,max_samples=0.7,class_weight='balanced',n_jobs=-1,random_state=42)
def loso(df,v,n=400):
    X=pd.get_dummies(df[['EcoType']+v],columns=['EcoType']).astype(float); X=X.fillna(X.median()).values
    p=np.zeros(len(y))
    for s in np.unique(sites):
        te=sites==s; p[te]=rf(n).fit(X[~te],y[~te]).predict_proba(X[te])[:,1]
    return p
res=[]
for name,v in {'Climate (current)':clim,'Climate + groundwater/root':clim+gw,'Groundwater/root only':gw}.items():
    p=loso(m,v); gs=pd.DataFrame({'s':sites,'y':y,'p':p}).groupby('s').mean()
    res.append(dict(set=name,AUC=roc_auc_score(y,p),bal_acc=balanced_accuracy_score(y,(p>=.5).astype(int)),site_r=np.corrcoef(gs.y,gs.p)[0,1],
                    majority=f"{((gs.y>.5)==(gs.p>.5)).sum()}/{len(gs)}")); print(res[-1],flush=True)
# permutation of site-level gw attributes
sa=m.groupby('SITE_ID')[gw].first(); rng=np.random.default_rng(3); perm=[]
for i in range(int(sys.argv[1]) if len(sys.argv)>1 else 20):
    sp=sa.copy(); sp.index=rng.permutation(sp.index.values)
    mm=m.drop(columns=gw).merge(sp,left_on='SITE_ID',right_index=True,how='left')
    perm.append(roc_auc_score(y,loso(mm,clim+gw,150)))
print("perm AUC (climate+gw, shuffled gw): mean %.3f, 95th %.3f, max %.3f, n=%d"%(np.mean(perm),np.quantile(perm,.95),np.max(perm),len(perm)))
pd.DataFrame(res).to_csv('gw_loso.csv',index=False)
