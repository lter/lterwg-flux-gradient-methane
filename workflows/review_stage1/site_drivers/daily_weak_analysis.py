import warnings; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from scipy.stats import wilcoxon,spearmanr
from sklearn.metrics import roc_auc_score
pd.set_option('display.width',200)
A=pd.read_pickle('daily_wetness.pkl'); O=A[A.obs_day&A.flux.notna()&A.sat_rz.notna()].copy()
print(pd.crosstab(O.site_class,O.day_class).to_string())
wk=O[O.site_class.isin(['weak-sink-site','weak-source-site'])].copy()
wd=wk[wk.day_class.isin(['weak-sink-day','weak-source-day'])].copy(); wd['src']=(wd.day_class=='weak-source-day').astype(int)
wk['src']=(wk.flux>0).astype(int)
print('\nweak sites: observed days',len(wk),' weak days',len(wd),' sites',wd.SITE_ID.nunique())
V=['sat_rz','above_fc_rz','sat_deep','above_fc_deep','sat_rz_anom','sat_rz_mean7','sat_rz_mean14','days_above_fc_rz_14','dsat_rz_3','sat_deep_anom','Tsoil_anom','VPD','SW']
rows=[]
for lab,d in [('weak-source-day vs weak-sink-day',wd),('any source-day vs sink-day',wk)]:
    for meth in ['all','GF','EC']:
        dd=d if meth=='all' else d[d.method==meth]
        for v in V:
            aucs=pd.Series({s:roc_auc_score(g.src,g[v]) for s,g in dd.dropna(subset=[v]).groupby("SITE_ID") if g.src.sum()>=15 and (1-g.src).sum()>=15 and g[v].std()>0})
            if len(aucs)<4: continue
            rows.append(dict(contrast=lab,method=meth,variable=v,sites=len(aucs),median_within_site_AUC=aucs.median(),pct_sites_gt_half=(aucs>0.5).mean(),wilcoxon_p=wilcoxon(aucs-0.5).pvalue))
T=pd.DataFrame(rows); T.round(3).to_csv('daily_weak_within_site_auc.csv',index=False)
print(T[T.method=='all'].round(3).to_string(index=False)); print(T[(T.method!='all')&T.variable.isin(['sat_rz','above_fc_rz','sat_deep','days_above_fc_rz_14','Tsoil_anom'])].round(3).to_string(index=False))
# event contrast: share of weak-source-days when root zone above vs below field capacity
ev=[]
for s,g in wd.groupby('SITE_ID'):
    a=g[g.above_fc_rz>0]; b=g[g.above_fc_rz<=0]
    if len(a)>=10 and len(b)>=10: ev.append(dict(SITE_ID=s,method=g.method.iloc[0],site_class=g.site_class.iloc[0],src_share_wet=a.src.mean(),src_share_dry=b.src.mean(),n_wet=len(a),n_dry=len(b)))
E=pd.DataFrame(ev); E['diff']=E.src_share_wet-E.src_share_dry; E.round(3).to_csv('daily_weak_wet_vs_dry_days.csv',index=False)
print('\nweak-source-day share, root zone above vs below field capacity (sites with >=10 days each):',len(E),'sites; median diff %.3f; %.0f%% sites higher when wet; wilcoxon p %.3f'%(E['diff'].median(),100*(E['diff']>0).mean(),wilcoxon(E['diff']).pvalue))
print(E.groupby(['method','site_class'])['diff'].agg(['median','size']).round(3))
# coupling vs root depth (vegetative-transport prediction)
rt=pd.read_csv('site_table_wetness.csv')[['SITE_ID','root_m']]
cp=pd.DataFrame([dict(SITE_ID=s,auc=roc_auc_score(g.src,g.above_fc_rz)) for s,g in wd.groupby('SITE_ID') if g.src.sum()>=15 and (1-g.src).sum()>=15 and g.above_fc_rz.std()>0]).merge(rt,on='SITE_ID')
print('within-site wetness coupling (AUC above_fc_rz) vs root depth: rho %.2f p %.3f n=%d'%(*spearmanr(cp.root_m,cp.auc),len(cp)))
