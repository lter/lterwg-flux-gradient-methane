import pandas as pd,numpy as np
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, balanced_accuracy_score
g=pd.read_csv('site_gw_root.csv').rename(columns={'Site':'SITE_ID'})
g['root_m']=g.root_depth_m/1000; g['gap_m']=g.wtd_m-g.root_m; g['log_wtd']=np.log10(g.wtd_m); g['log_root']=np.log10(g.root_m)
g['log_gap_ratio']=np.log10(g.wtd_m/g.root_m)
m=pd.read_csv('neon_month_sign.csv')
s=m.groupby(['SITE_ID','EcoType']).agg(src=('src','mean'),n=('src','size'),flux=('g','mean')).reset_index().merge(g,on='SITE_ID')
print("Sites:",len(s))
for v in ['wtd_m','root_m','gap_m','log_gap_ratio','wtd_unc_m']:
    d=s.dropna(subset=[v]); r,p=spearmanr(d[v],d.src); r2,p2=spearmanr(d[v],d.flux)
    print(f"{v:14s} rho(source share)={r:+.2f} p={p:.3f} | rho(mean flux)={r2:+.2f} p={p2:.3f}")
s['grp']=pd.cut(s.src,[-0.01,0.33,0.67,1],labels=['mostly sink','mixed','mostly source'])
print(s.groupby('grp',observed=True)[['wtd_m','root_m','gap_m']].median().round(1))
print(s.sort_values('src')[['SITE_ID','EcoType','src','wtd_m','wtd_unc_m','root_m','gap_m']].round(2).to_string(index=False))
s.to_csv('site_table_gw.csv',index=False)
