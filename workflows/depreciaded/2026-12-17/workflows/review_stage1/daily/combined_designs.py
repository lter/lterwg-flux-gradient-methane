import warnings; warnings.filterwarnings('ignore')
exec(open('/home/claude/nd/daily_models.py').read())
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import balanced_accuracy_score
from scipy.stats import spearmanr
ABS=['Tair','Tsoil','VSWC','VSWC_deep','VPD','SW','P7','P30','T7']
A=A.copy(); A['EcoF']=A.EcoType.map({'Forest':0,'Grassland':1,'Shrubland':2})
ALL=A[A[ANOM+ABS].notna().all(axis=1)&A.log_wtd.notna()].reset_index(drop=True)
O=ALL[ALL.obs_day&ALL.flux.notna()&ALL.se.notna()].reset_index(drop=True)
O['lab3']=np.where(~O.confident,1,np.where(O.flux>0,2,0))
print(pd.crosstab(O.method,O.lab3,normalize='index').round(2))
sw=1/O.groupby('SITE_ID').SITE_ID.transform('size').values; sw=sw/sw.mean()
tau2=np.nanmedian(O.se**2); iv=1/(O.se.values**2+tau2); iv=iv/np.mean(iv)
groups=O.group.values
def run_cls(feats):
    X=O[feats].values; y=O.lab3.values; P=np.full((len(ALL),3),np.nan)
    for g in np.unique(groups):
        te=groups==g
        m=RandomForestClassifier(n_estimators=150,min_samples_leaf=30,max_depth=10,max_samples=0.5,class_weight='balanced',n_jobs=-1,random_state=1).fit(X[~te],y[~te],sample_weight=sw[~te])
        k=(ALL.group==g).values; P[k]=m.predict_proba(ALL.loc[k,feats].values)
    return P
def run_reg(feats,w):
    X=O[feats].values; y=O.flux.values; p=np.full(len(ALL),np.nan)
    for g in np.unique(groups):
        te=groups==g
        m=RandomForestRegressor(n_estimators=150,min_samples_leaf=30,max_depth=12,max_samples=0.5,n_jobs=-1,random_state=1).fit(X[~te],y[~te],sample_weight=w[~te])
        k=(ALL.group==g).values; p[k]=m.predict(ALL.loc[k,feats].values)
    return p
F1=ANOM+WT+['EcoF']; F2=ANOM+ABS+WT+['EcoF']
ALL[['P_sink','P_near','P_src']]=run_cls(F1); print('cls done',flush=True)
ALL['pred_reg']=run_reg(F2,sw*iv); print('reg done',flush=True)
ALL['pred_reg_unw']=run_reg(F2,sw); print('reg unweighted done',flush=True)
ALL.to_pickle('alldays_combined_pred.pkl')
