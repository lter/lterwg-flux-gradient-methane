import pandas as pd,numpy as np
from sklearn.metrics import roc_auc_score
from scipy.stats import spearmanr
ALL=pd.read_pickle('alldays_pred.pkl')
pc=[c for c in ALL.columns if c.startswith('p_')]
dm=ALL.groupby(['SITE_ID','method','Year','month'])[pc].mean().reset_index()
cm=pd.read_csv('/home/claude/ec/combined_months_ec_noAI.csv')[['SITE_ID','Year','month','method','src','p']].rename(columns={'p':'p_monthly_model'})
ec=pd.read_csv('/home/claude/ec/ec_monthly.csv')[['SITE_ID','Year','month','exchange_class']]
m=cm.merge(dm,on=['SITE_ID','method','Year','month']).merge(ec,on=['SITE_ID','Year','month'],how='left')
m=m.dropna(subset=pc+['p_monthly_model'])
y=m.src.astype(int).values
rows=[]
for c in ['p_monthly_model']+pc:
    r=dict(predictor=c.replace('p_',''),months=len(m),sites=m.SITE_ID.nunique(),AUC=roc_auc_score(y,m[c]))
    for mm in ['GF','EC']:
        k=(m.method==mm).values; r['AUC_'+mm]=roc_auc_score(y[k],m.loc[k,c])
    g=m.groupby('SITE_ID').agg(y=('src','mean'),p=(c,'mean')); r['site_r']=np.corrcoef(g.y,g.p)[0,1]
    e=m[m.exchange_class.notna()]; o=e.exchange_class.map({'Weak-sink':0,'Fluctuating':1,'Weak-source':2})
    r['EC_class_rho']=spearmanr(o,e[c])[0]
    k=e.exchange_class!='Fluctuating'; r['EC_AUC_confident_months']=roc_auc_score((e.exchange_class[k]=='Weak-source').astype(int),e.loc[k,c])
    rows.append(r)
out=pd.DataFrame(rows).round(3); print(out.to_string(index=False)); out.to_csv('monthly_from_daily_vs_monthly_model.csv',index=False)
m.to_csv('monthly_from_daily_predictions.csv',index=False)
