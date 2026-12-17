import pandas as pd,numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, balanced_accuracy_score
O="METHANE_v3b_bouchet/METHANE/OUTPUT/"
d=pd.read_csv(O+"NEON_ERA5_gapfilled_30min.csv.gz",usecols=['SITE_ID','Year','month','EcoType','ERA5_Tair_C','ERA5_VSWC','gapfilled_CH4_mgC_30min'])
m=d.groupby(['SITE_ID','EcoType','Year','month']).agg(flux=('gapfilled_CH4_mgC_30min','sum'),T=('ERA5_Tair_C','mean'),V=('ERA5_VSWC','mean')).reset_index()
a=pd.read_csv(O+"NEON_scale_annual_budget_summary.csv")[['SITE_ID','MAP','MAT']].drop_duplicates('SITE_ID')
m=m.merge(a,on='SITE_ID'); m=m[~m.EcoType.str.contains('Wetland|Crop',case=False)]
m['AI']=np.where(m.MAT>-9,m.MAP/(m.MAT+10),np.nan)
m=m[np.isfinite(m.AI)&np.isfinite(m['T'])&np.isfinite(m.V)&(m.AI>=15)]
soil=pd.read_csv("Soil_Biogeochem_RootBiomass.csv").rename(columns={'siteID':'SITE_ID'})
soilv=['carbonTot','nitrogenTot','ctonRatio','acidity','sandTotal','siltTotal','clayTotal','dryMass']
soil=soil[['SITE_ID']+soilv].groupby('SITE_ID').mean().reset_index()
c=pd.read_csv("canopy_commbined.csv").rename(columns={'Site':'SITE_ID'}).groupby('SITE_ID').first().reset_index()
vegv=['EVI.mean','NDVI.mean','LAI.mean','PRI.mean','CHM.mean','SAVI.mean','canopyHeight_m']
strv=['Cutoff05-CVH','Cutoff05-GFP','Cutoff05-RumpleIndex','Cutoff05-VCI','Cutoff05-Grain10-FHD','Cutoff05-MCH','Cutoff05-TopRugosity']
c=c[['SITE_ID']+vegv+strv]
m=m.merge(soil,on='SITE_ID',how='left').merge(c,on='SITE_ID',how='left')
miss=m.groupby('SITE_ID')[soilv+vegv+strv].apply(lambda x:x.isna().all().sum()); print("sites missing any attribute:",miss[miss>0].to_dict())
m['y']=(m.flux>0).astype(int); sites=m.SITE_ID.values; y=m.y.values
print("months",len(m),"sites",m.SITE_ID.nunique(),"sink",(y==0).sum())
clim=['T','V','MAP','MAT','AI']
sets={'Climate (current Stage 1)':clim,'Climate + soil':clim+soilv,'Climate + vegetation':clim+vegv,
      'Climate + canopy structure':clim+strv,'Climate + soil + veg + structure':clim+soilv+vegv+strv,
      'Site attributes only (soil+veg+structure)':soilv+vegv+strv,'Soil only':soilv}
def rf(): return RandomForestClassifier(n_estimators=400,min_samples_leaf=20,max_depth=8,max_samples=0.7,class_weight='balanced',n_jobs=-1,random_state=42)
res=[]
for name,v in sets.items():
    X=pd.get_dummies(m[['EcoType']+v],columns=['EcoType']).astype(float)
    X=X.fillna(X.median()).values
    p=np.zeros(len(y))
    for s in np.unique(sites):
        te=sites==s; p[te]=rf().fit(X[~te],y[~te]).predict_proba(X[te])[:,1]
    g=pd.DataFrame({'s':sites,'y':y,'p':p}).groupby('s').mean()
    w=[roc_auc_score(gg.y,gg.p) for _,gg in pd.DataFrame({'s':sites,'y':y,'p':p}).groupby('s') if gg.y.nunique()==2]
    res.append(dict(set=name,n_pred=len(v),AUC=roc_auc_score(y,p),bal_acc=balanced_accuracy_score(y,(p>=0.5).astype(int)),
        site_r=np.corrcoef(g.y,g.p)[0,1],site_majority_correct=f"{((g.y>0.5)==(g.p>0.5)).sum()}/{len(g)}",within_site_AUC=np.median(w)))
    print(res[-1],flush=True)
r=pd.DataFrame(res).round(2); print(r.to_string(index=False)); r.to_csv("/tmp/loso_site_predictors.csv",index=False)
# bootstrap CI for best AUC across sites
