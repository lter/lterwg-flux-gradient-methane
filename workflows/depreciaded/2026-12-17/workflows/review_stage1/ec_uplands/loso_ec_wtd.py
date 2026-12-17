import pandas as pd,numpy as np
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
m=pd.read_csv('/home/claude/ec/combined_months_ec_noAI.csv')
g=pd.concat([pd.read_csv('site_gw_root.csv').rename(columns={'Site':'SITE_ID','root_depth_m':'root_mm'})[['SITE_ID','wtd_m','root_mm']],
             pd.read_csv('ec_site_wtd_root.csv')[['SITE_ID','wtd_m','root_mm']]])
g['root_m']=g.root_mm/1000; g['log_wtd']=np.log10(g.wtd_m); g['log_root']=np.log10(g.root_m); g['log_gap_ratio']=np.log10(g.wtd_m/g.root_m)
m=m.merge(g,on='SITE_ID').dropna(subset=['log_wtd','log_root']).reset_index(drop=True)
print('sites',m.SITE_ID.nunique(),'months',len(m), m.groupby('method').SITE_ID.nunique().to_dict())
s=m.groupby(['SITE_ID','method']).agg(src=('src','mean'),wtd=('wtd_m','first'),root=('root_m','first'),gr=('log_gap_ratio','first')).reset_index()
for sub,d in [('all',s),('GF',s[s.method=='GF']),('EC',s[s.method=='EC'])]:
    print(sub,'n',len(d),' '.join(f"{v}: rho={spearmanr(d[v],d.src)[0]:.2f} p={spearmanr(d[v],d.src)[1]:.3f}" for v in ['wtd','root','gr']))
def rf(): return RandomForestClassifier(n_estimators=400,min_samples_leaf=20,max_depth=8,max_samples=0.7,class_weight='balanced',n_jobs=-1,random_state=42)
y=m.src.astype(int).values; sites=m.SITE_ID.values; meth=m.method.values
res=[]
for label,v in [('climate',['T','V','MAP','MAT']),('climate + water table/root',['T','V','MAP','MAT','log_wtd','log_root','log_gap_ratio']),('water table/root only',['log_wtd','log_root','log_gap_ratio'])]:
    X=pd.get_dummies(m[['EcoType']+v],columns=['EcoType']).astype(float).values; p=np.zeros(len(y))
    for st in np.unique(sites):
        te=sites==st; p[te]=rf().fit(X[~te],y[~te]).predict_proba(X[te])[:,1]
    gg=pd.DataFrame({'s':sites,'y':y,'p':p}).groupby('s').mean()
    r=dict(set=label,AUC_all=roc_auc_score(y,p),AUC_GF=roc_auc_score(y[meth=='GF'],p[meth=='GF']),AUC_EC=roc_auc_score(y[meth=='EC'],p[meth=='EC']),site_r=np.corrcoef(gg.y,gg.p)[0,1])
    res.append(r); print({k:(round(x,3) if isinstance(x,float) else x) for k,x in r.items()},flush=True)
pd.DataFrame(res).round(3).to_csv('loso_ec_gf_watertable.csv',index=False)
