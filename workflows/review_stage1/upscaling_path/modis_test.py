import warnings; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from scipy.stats import spearmanr,mannwhitneyu
from sklearn.metrics import roc_auc_score
from sklearn.ensemble import RandomForestRegressor,RandomForestClassifier
M=pd.read_csv('site_modis_annual.csv'); S=pd.read_csv('tower_vs_soilsink.csv').merge(M,on='SITE_ID',how='left')
S=S.merge(pd.read_csv('/home/claude/nd/site_groups_25km.csv')[['SITE_ID','group']],on='SITE_ID')
print('sites with MODIS GPP',S.GPP_gC.notna().sum(),'missing',S[S.GPP_gC.isna()].SITE_ID.tolist())
S['ET_over_P']=S.ET_mm/S.MAP
V=['GPP_gC','NPP_gC','ET_mm','ET_over_P']
w=S[S.cls.isin(['weak sink','weak source'])].copy(); w['src']=(w.cls=='weak source').astype(int)
rows=[]
for v in V:
    d=S.dropna(subset=[v]); dw=w.dropna(subset=[v])
    rows.append(dict(variable=v,rho_flux_all=spearmanr(d[v],d.flux)[0],p_all=spearmanr(d[v],d.flux)[1],rho_src_months=spearmanr(d[v],d.pct_src_months)[0],
        AUC_weak_source_site=roc_auc_score(dw.src,dw[v]),MW_p=mannwhitneyu(dw[dw.src==1][v],dw[dw.src==0][v]).pvalue,
        weak_sink_median=dw[dw.src==0][v].median(),weak_source_median=dw[dw.src==1][v].median(),
        AUC_GF=roc_auc_score(dw[dw.method=='GF'].src,dw[dw.method=='GF'][v]),AUC_EC=roc_auc_score(dw[dw.method=='EC'].src,dw[dw.method=='EC'][v])))
T=pd.DataFrame(rows); pd.set_option('display.width',250); print(T.round(3).to_string(index=False)); T.round(3).to_csv('modis_site_test.csv',index=False)
# held-out (grouped) tests
def loso_reg(d,F):
    p=np.zeros(len(d)); d=d.reset_index(drop=True)
    for g in d.group.unique():
        te=(d.group==g).values; p[te]=RandomForestRegressor(n_estimators=500,min_samples_leaf=3,random_state=1).fit(d.loc[~te,F],np.arcsinh(d.flux[~te])).predict(d.loc[te,F])
    return np.sinh(p),d
def loso_cls(d,F):
    p=np.zeros(len(d)); d=d.reset_index(drop=True)
    for g in d.group.unique():
        te=(d.group==g).values
        if d.src[~te].nunique()<2: p[te]=d.src[~te].mean(); continue
        p[te]=RandomForestClassifier(n_estimators=500,min_samples_leaf=2,class_weight='balanced',random_state=1).fit(d.loc[~te,F],d.src[~te]).predict_proba(d.loc[te,F])[:,1]
    return p,d
S['Eco']=S.EcoType.map({'Forest':0,'Grassland':1,'Shrubland':2}); w['Eco']=w.EcoType.map({'Forest':0,'Grassland':1,'Shrubland':2})
out=[]
for lab,F in [('ecosystem type only',['Eco']),('MODIS GPP/NPP/ET + type',['GPP_gC','NPP_gC','ET_mm','Eco']),('MODIS + climate + type',['GPP_gC','NPP_gC','ET_mm','MAT','MAP','Eco']),('MODIS + climate + roots/water table + type',['GPP_gC','NPP_gC','ET_mm','MAT','MAP','root_m','wtd_m','Eco'])]:
    d=S.dropna(subset=F); p,dd=loso_reg(d,F)
    d2=w.dropna(subset=F); pc,dd2=loso_cls(d2,F)
    out.append(dict(predictors=F and lab,sites=len(d),site_flux_rho=spearmanr(dd.flux,p)[0],site_flux_r=np.corrcoef(dd.flux,p)[0,1],
        MAE=np.mean(np.abs(dd.flux-p)),weak_sites=len(d2),AUC_weak_source_site=roc_auc_score(dd2.src,pc)))
O=pd.DataFrame(out); print(O.round(3).to_string(index=False)); O.round(3).to_csv('modis_site_loso.csv',index=False)
S.to_csv('site_table_modis.csv',index=False)
