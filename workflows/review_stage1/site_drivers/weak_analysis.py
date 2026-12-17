import warnings; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu,spearmanr
from sklearn.metrics import roc_auc_score
M=pd.read_csv('monthly_flux_wetness.csv'); R=pd.read_csv('site_rootzone_soil.csv'); W=pd.read_csv('/home/claude/wad2m/site_wad2m_summary.csv')
A=pd.read_csv('site_attribute_table.csv')[['SITE_ID','method','EcoType','cls','flux','wtd_m','root_m','wrb','herb_wetland_1000m','water_1000m','tree_1000m','day_minus_night','rho_VPD_within_day']]
sm=M.groupby('SITE_ID').agg(sat_rz=('sat_rz','mean'),wet_above_fc_rz=('wet_above_fc_rz','mean'),sat_deep=('sat_deep','mean'),wet_above_fc_deep=('wet_above_fc_deep','mean'),
    frac_months_rz_above_fc=('wet_above_fc_rz',lambda x:(x>0).mean()),frac_months_deep_above_fc=('wet_above_fc_deep',lambda x:(x>0).mean()),
    sm_rz=('sm_rz','mean'),sm_rz_cv=('sm_rz',lambda x:x.std()/x.mean()),pct_src_months=('flux',lambda x:(x>0).mean())).reset_index()
S=A.merge(R,on='SITE_ID',how='left').merge(W,on='SITE_ID',how='left').merge(sm,on='SITE_ID',how='left')
S.to_csv('site_table_wetness.csv',index=False)
wk=S[S.cls.isin(['weak sink','weak source'])].copy(); wk['is_src']=(wk.cls=='weak source').astype(int)
V=['Fw_mean','Fw_annmax','Fw_min','Fw_seasonal_amp','sat_rz','wet_above_fc_rz','frac_months_rz_above_fc','sat_deep','wet_above_fc_deep','frac_months_deep_above_fc','sm_rz','sm_rz_cv',
   'rz_clay','rz_sand','rz_bd','rz_om','rz_cf','rz_phi','rz_fc','rz_afp','afp_min_profile','afp_sub','clay_contrast','bd_sub','wtd_m','root_m','herb_wetland_1000m','tree_1000m']
rows=[]
for v in V:
    d=wk.dropna(subset=[v])
    if d.is_src.nunique()<2: continue
    a=d[d.is_src==1][v]; b=d[d.is_src==0][v]
    rows.append(dict(variable=v,n=len(d),weak_sink_median=b.median(),weak_source_median=a.median(),AUC_source=roc_auc_score(d.is_src,d[v]),MW_p=mannwhitneyu(a,b).pvalue,
                     rho_flux=spearmanr(d[v],d.flux)[0],rho_flux_p=spearmanr(d[v],d.flux)[1],rho_pct_src_months=spearmanr(d[v],d.pct_src_months)[0]))
T=pd.DataFrame(rows).sort_values('MW_p'); T.round(3).to_csv('weak_site_comparison.csv',index=False); print('SITE LEVEL (weak sink n=%d, weak source n=%d)'%((wk.is_src==0).sum(),(wk.is_src==1).sum())); print(T.round(3).to_string(index=False))
# continuous across weak range incl. near-zero: share of source months
print('\nrestrictive_layer:',wk.groupby('cls').restrictive_layer.agg(['sum','size']).to_dict())
# MONTH LEVEL within weak sites
m=M[M.cls.isin(['weak sink','weak source'])].dropna(subset=['sat_rz']).copy(); m['src']=(m.flux>0).astype(int)
mv=['sat_rz','wet_above_fc_rz','sat_deep','wet_above_fc_deep','sm_rz_rel','Fw_m']
print('\nMONTH LEVEL (weak sites): n months',len(m),'sites',m.SITE_ID.nunique())
for v in mv:
    d=m.dropna(subset=[v]); an=d[v]-d.groupby('SITE_ID')[v].transform('mean'); fa=d.flux-d.groupby('SITE_ID').flux.transform('mean')
    ws=[spearmanr(g[v],g.flux)[0] for _,g in d.groupby('SITE_ID') if len(g)>=12 and g[v].std()>0]
    wa=[roc_auc_score(g.src,g[v]) for _,g in d.groupby('SITE_ID') if g.src.sum()>=3 and (1-g.src).sum()>=3 and g[v].std()>0]
    print(f"{v:22s} pooled AUC(source month) {roc_auc_score(d.src,d[v]):.2f} | within-site anomaly rho {spearmanr(an,fa)[0]:.2f} | median within-site rho {np.median(ws):.2f} (n={len(ws)}, {np.mean(np.array(ws)>0)*100:.0f}% positive) | median within-site AUC {np.median(wa):.2f} (n={len(wa)})")
