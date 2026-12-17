import warnings; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
M=pd.read_csv('/home/claude/site/monthly_flux_wetness.csv'); d=pd.read_csv('/home/claude/matrix_memo/matrix_site_data.csv')
s=pd.read_csv('/home/claude/memo/sites_memo.csv')[['SITE_ID','MAT','lMAP']]
G=pd.read_csv('/home/claude/nd/site_groups_25km.csv')[['SITE_ID','group']]
attr=['root_m','wtd_m','rz_clay','rz_sand','LAI_peak','GPP_gC','herb_wetland_1000m','water_1000m']
M=M[M.SITE_ID.isin(d.SITE_ID)].drop(columns=['cls','EcoType']).merge(d[['SITE_ID','cls','EcoType']+attr],on='SITE_ID').merge(s,on='SITE_ID').merge(G,on='SITE_ID')
M=M.dropna(subset=['sat_rz']); M['y']=(M.flux>0).astype(int); M['ms']=np.sin(2*np.pi*M.month/12); M['mc']=np.cos(2*np.pi*M.month/12)
for e in ['Forest','Grassland','Shrubland']: M['eco_'+e]=(M.EcoType==e).astype(int)
clim=['MAT','lMAP','ms','mc','sat_rz','sat_deep','Fw_m']; site=attr+['eco_Forest','eco_Grassland','eco_Shrubland']
def loso(X,lab,data):
    p=np.full(len(data),np.nan); Xv=data[X].fillna(data[X].median()).values
    for g in data.group.unique():
        te=(data.group==g).values
        m=RandomForestClassifier(300,min_samples_leaf=10,n_jobs=-1,random_state=1).fit(Xv[~te],data.y.values[~te]); p[te]=m.predict_proba(Xv[te])[:,1]
    return roc_auc_score(data.y,p)
out=[]
for sub,data in [('all sites',M),('weak sites',M[M.cls.str.startswith('weak')])]:
    data=data.reset_index(drop=True)
    a1=loso(clim,'clim',data); a2=loso(clim+site,'site',data)
    rng=np.random.default_rng(0); null=[]
    for k in range(20):
        sites=data.SITE_ID.unique(); perm=dict(zip(sites,rng.permutation(sites)))
        A=data.groupby('SITE_ID')[site].first(); dp=data.copy(); dp[site]=A.loc[dp.SITE_ID.map(perm)].values
        null.append(loso(clim+site,'null',dp))
    out.append(dict(subset=sub,months=len(data),sites=data.SITE_ID.nunique(),AUC_climate=a1,AUC_climate_site=a2,null_median=np.median(null),null_max=np.max(null)))
    print(out[-1],flush=True)
pd.DataFrame(out).round(3).to_csv('month_loso_v71.csv',index=False)
