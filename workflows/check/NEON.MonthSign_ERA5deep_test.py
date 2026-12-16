import pandas as pd, numpy as np
from scipy.stats import spearmanr, wilcoxon
from sklearn.metrics import roc_auc_score
from sklearn.ensemble import RandomForestClassifier
e=pd.read_csv('era5_deep_monthly.csv'); e['time']=pd.to_datetime(e.time); e['Year']=e.time.dt.year; e['month']=e.time.dt.month
e=e.rename(columns={'soil_moisture_0_to_7cm':'sm0','soil_moisture_7_to_28cm':'sm1','soil_moisture_28_to_100cm':'sm2','soil_moisture_100_to_255cm':'sm3'})
m=pd.read_csv('neon_month_sign.csv').merge(e[['SITE_ID','Year','month','sm0','sm1','sm2','sm3']],on=['SITE_ID','Year','month'],how='left')
m['grad']=m.sm3-m.sm1          # deep minus shallow (wetter at depth >0)
for v in ['sm2','sm3','grad']:
    m[v+'_anom']=m[v]-m.groupby(['SITE_ID','month'])[v].transform('mean')   # vs site climatology for that calendar month
    m[v+'_z']=(m[v]-m.groupby('SITE_ID')[v].transform('mean'))/m.groupby('SITE_ID')[v].transform('std')
print("missing ERA5 months:",m.sm3.isna().sum(),"of",len(m))
# 1) within-site: AUC of deep moisture (z within site) for source months, sites with both signs
for v in ['sm2_z','sm3_z','grad_z','sm3_anom']:
    a=[]
    for s,g in m.dropna(subset=[v]).groupby('SITE_ID'):
        if g.src.nunique()==2 and g.src.sum()>=5 and (~g.src).sum()>=5: a.append(roc_auc_score(g.src,g[v]))
    a=np.array(a); print(f"within-site AUC {v:9s}: median {np.median(a):.2f}, n={len(a)}, sites>0.5: {(a>0.5).sum()}, Wilcoxon p={wilcoxon(a-0.5).pvalue:.3f}")
# pooled within-site quintiles
m['q']=m.groupby('SITE_ID').sm3.transform(lambda x: pd.qcut(x.rank(method='first'),5,labels=False))
print("% source by within-site deep(100-255cm) moisture quintile:", (m.groupby('q').src.mean()*100).round(1).to_dict())
# 2) site-level
s=m.groupby('SITE_ID').agg(src=('src','mean'),sm3=('sm3','mean'),sm2=('sm2','mean'),grad=('grad','mean')).dropna()
for v in ['sm2','sm3','grad']: print(f"site-level rho({v}, source share)= %.2f p=%.3f"%spearmanr(s[v],s.src))
m.to_csv('month_sign_era5deep.csv',index=False)
