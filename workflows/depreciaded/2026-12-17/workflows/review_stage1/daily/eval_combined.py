import pandas as pd,numpy as np
from sklearn.metrics import roc_auc_score,balanced_accuracy_score
from scipy.stats import spearmanr,pearsonr
C=pd.read_pickle('alldays_combined_pred.pkl')
B=pd.read_pickle('alldays_pred.pkl')[['SITE_ID','day','p_anomalies+season+water table/root']].rename(columns={'p_anomalies+season+water table/root':'p_bin'})
C=C.merge(B,on=['SITE_ID','day'],how='left')
cols=['P_sink','P_near','P_src','pred_reg','pred_reg_unw','p_bin']
M=C.groupby(['SITE_ID','method','Year','month'])[cols].mean().reset_index()
oc=pd.read_csv('obs_month_class.csv'); M=oc.merge(M,on=['SITE_ID','method','Year','month']).dropna(subset=cols)
O=C[C.obs_day&C.flux.notna()&C.se.notna()]; lab=np.where(~O.confident,1,np.where(O.flux>0,2,0))
prior=np.bincount(lab,minlength=3)/len(lab)
M['cls_pred']=np.array(['Weak-sink','Fluctuating','Weak-source'])[np.argmax(M[['P_sink','P_near','P_src']].values/prior,1)]
ordmap={'Weak-sink':0,'Fluctuating':1,'Weak-source':2}; M['ord']=M.cls.map(ordmap)
M['s_bin']=M.p_bin; M['s_cls']=M.P_src-M.P_sink; M['s_reg']=M.pred_reg; M['s_regu']=M.pred_reg_unw
rows=[]
for mth in ['GF','EC','all']:
    d=M if mth=='all' else M[M.method==mth]
    nf=d[d.cls!='Fluctuating']; y=(nf.cls=='Weak-source').astype(int); fz=(d.cls=='Fluctuating').astype(int)
    for name,sc,near in [('binary sign (current daily)','s_bin',-(d.p_bin-0.5).abs()),('3-class daily','s_cls',d.P_near),
                         ('flux regression, precision-weighted','s_reg',-d.pred_reg.abs()),('flux regression, unweighted','s_regu',-d.pred_reg_unw.abs())]:
        r=dict(months=mth,model=name,n=len(d),sign_AUC_clear_months=roc_auc_score(y,nf[sc]),nearzero_AUC=roc_auc_score(fz,near),ordinal_rho=spearmanr(d.ord,d[sc])[0])
        if name=='3-class daily': r['bal_acc_3class']=balanced_accuracy_score(d.cls,d.cls_pred)
        if 'regression' in name:
            r['monthly_flux_r']=pearsonr(d['mean'],d[sc])[0]
            g=d.groupby('SITE_ID').agg(o=('mean','mean'),p=(sc,'mean')); r['site_meanflux_r']=pearsonr(g.o,g.p)[0]
            r['site_sign_agree']=((g.o>0)==(g.p>0)).mean()
        g=d.groupby('SITE_ID').agg(f=('cls',lambda x:(x=='Fluctuating').mean()),s=('cls',lambda x:(x=='Weak-source').mean()),pn=('P_near','mean'),ps=('P_src','mean'),sc=(sc,'mean'))
        r['site_r_source_share']=pearsonr(g.s,g.sc)[0]
        if name=='3-class daily': r['site_r_fluct_share']=pearsonr(g.f,g.pn)[0]
        rows.append(r)
R=pd.DataFrame(rows).round(3); print(R.to_string(index=False)); R.to_csv('combined_designs_monthly_eval.csv',index=False)
print(pd.crosstab([M.method,M.cls],M.cls_pred))
M.to_csv('combined_designs_monthly.csv',index=False)
