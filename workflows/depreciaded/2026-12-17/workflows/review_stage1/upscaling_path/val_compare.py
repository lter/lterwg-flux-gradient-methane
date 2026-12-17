import pandas as pd,numpy as np
from scipy.stats import spearmanr
v=pd.read_csv('val_ch4_9min.csv.gz'); v['t']=pd.to_datetime(v['timeEndA.local'])
print(v[['FG_mean','EC_mean']].abs().quantile([.5,.9,.99]).T)
v=v[(v.cross_grad_flag!=1)&v.FG_mean.notna()]
K=12.011*86400/1000   # umol m-2 s-1 -> mg C m-2 d-1
v.loc[v.site.isin(['SE-Svb','US-Uaf']),['FG_mean','EC_mean']]/=1000
lim=v.groupby('site').FG_mean.transform(lambda x:x.abs().quantile(0.99)); v=v[v.FG_mean.abs()<=lim]
v['pair']=v.TowerPosition_A.astype(str)+'_'+v.TowerPosition_B.astype(str)
# GF ensemble per timestamp (median over approaches and pairs) and matched EC
e=v.groupby(['site','t']).agg(GF=('FG_mean','median'),EC=('EC_mean','first'),n=('FG_mean','size')).reset_index()
e['day']=e.t.dt.floor('D')
d=e.dropna(subset=['EC']).groupby(['site','day']).agg(GF=('GF','mean'),EC=('EC','mean'),n=('GF','size')).reset_index()
d=d[d.n>=20]; d[['GF','EC']]*=K
lab=lambda x:pd.cut(x,[-np.inf,-1,0,5,np.inf],labels=['strong-sink-day','weak-sink-day','weak-source-day','strong-source-day'])
d['GF_day']=lab(d.GF); d['EC_day']=lab(d.EC)
rows=[]
for s,g in d.groupby('site'):
    r=dict(site=s,days=len(g),GF_mean=g.GF.mean(),EC_mean=g.EC.mean(),GF_median=g.GF.median(),EC_median=g.EC.median(),
           GF_src_share=(g.GF>0).mean(),EC_src_share=(g.EC>0).mean(),sign_agree=((g.GF>0)==(g.EC>0)).mean(),
           daily_rho=spearmanr(g.GF,g.EC)[0],class_agree=(g.GF_day.astype(str)==g.EC_day.astype(str)).mean())
    for c in ['strong-sink-day','weak-sink-day','weak-source-day','strong-source-day']:
        r['GF_'+c]=(g.GF_day==c).mean(); r['EC_'+c]=(g.EC_day==c).mean()
    rows.append(r)
R=pd.DataFrame(rows); pd.set_option('display.width',250); print(R.round(3).T)
R.round(4).to_csv('val_gf_ec_daymix.csv',index=False); d.to_csv('val_gf_ec_daily.csv',index=False)
# does GF-EC difference depend on the height pair? (per pair, daily, matched)
p=v.dropna(subset=['EC_mean']).copy(); p['day']=p.t.dt.floor('D')
pp=p.groupby(['site','pair','day']).agg(GF=('FG_mean','mean'),EC=('EC_mean','mean'),n=('FG_mean','size')).reset_index(); pp=pp[pp.n>=10]; pp[['GF','EC']]*=K
q=pp.groupby(['site','pair']).agg(days=('day','size'),GF_mean=('GF','mean'),EC_mean=('EC','mean'),GF_src_share=('GF',lambda x:(x>0).mean()),EC_src_share=('EC',lambda x:(x>0).mean()),
    sign_agree=('GF',lambda x:np.nan)).reset_index()
q['sign_agree']=[((g.GF>0)==(g.EC>0)).mean() for _,g in pp.groupby(['site','pair'])]
print(q.round(3).to_string(index=False)); q.round(4).to_csv('val_gf_ec_by_pair.csv',index=False)
