import pandas as pd,numpy as np
def ccc(x,y):
    k=np.isfinite(x)&np.isfinite(y); x,y=x[k],y[k]
    if len(x)<10: return np.nan
    sxy=np.cov(x,y,bias=True)[0,1]; return 2*sxy/(x.var()+y.var()+(x.mean()-y.mean())**2)
v=pd.read_csv('val_ch4_9min.csv.gz'); v['t']=pd.to_datetime(v['timeEndA.local'])
v.loc[v.site.isin(['SE-Svb','US-Uaf']),['FG_mean','EC_mean']]/=1000
v=v[(v.cross_grad_flag!=1)&v.FG_mean.notna()&v.EC_mean.notna()]
lim=v.groupby('site').FG_mean.transform(lambda x:x.abs().quantile(0.99)); v=v[v.FG_mean.abs()<=lim]
K=12.011*86400/1000; v['GF']=v.FG_mean*K; v['EC']=v.EC_mean*K
v['pair']=v.TowerPosition_A.astype(str)+'_'+v.TowerPosition_B.astype(str); v['day']=v.t.dt.floor('D'); v['week']=v.t.dt.to_period('W').dt.start_time
rows=[]
for (s,a,p),g in v.groupby(['site','Approach','pair']):
    d=g.groupby('day').agg(GF=('GF','mean'),EC=('EC','mean'),n=('GF','size')); d=d[d.n>=10]
    w=g.groupby('week').agg(GF=('GF','mean'),EC=('EC','mean'),n=('GF','size')); w=w[w.n>=30]
    rows.append(dict(site=s,Approach=a,pair=p,n9=len(g),CCC_9min=ccc(g.GF.values,g.EC.values),r_9min=np.corrcoef(g.GF,g.EC)[0,1],
        days=len(d),CCC_daily=ccc(d.GF.values,d.EC.values),r_daily=d.GF.corr(d.EC),weeks=len(w),CCC_weekly=ccc(w.GF.values,w.EC.values),
        GF_mean=g.GF.mean(),EC_mean=g.EC.mean(),sign_agree_daily=((d.GF>0)==(d.EC>0)).mean(),GF_src_days=(d.GF>0).mean(),EC_src_days=(d.EC>0).mean(),
        sd_GF_daily=d.GF.std(),sd_EC_daily=d.EC.std()))
C=pd.DataFrame(rows)
ex=pd.read_csv('ccc_val_existing.csv'); ex=ex[ex.gas.isin(['CO2','H2O'])].groupby(['Site','gas','Approach','dLevelsAminusB']).CCC.max().unstack('gas').reset_index().rename(columns={'Site':'site','dLevelsAminusB':'pair','CO2':'CCC_CO2_maxseason','H2O':'CCC_H2O_maxseason'})
C=C.merge(ex,on=['site','Approach','pair'],how='left')
pd.set_option('display.width',260); print(C.round(3).to_string(index=False)); C.round(4).to_csv('ch4_ccc_by_pair_scale.csv',index=False)
