import pandas as pd,numpy as np
from scipy.stats import wilcoxon
v=pd.read_csv('/home/claude/modis/val_ch4_9min.csv.gz'); v['t']=pd.to_datetime(v['timeEndA.local'])
v=v[(v.cross_grad_flag!=1)&v.FG_mean.notna()]
v.loc[v.site.isin(['SE-Svb','US-Uaf']),['FG_mean','EC_mean']]/=1000   # -> umol m-2 s-1
lim=v.groupby('site').FG_mean.transform(lambda x:x.abs().quantile(0.99)); v=v[v.FG_mean.abs()<=lim]
e=v.groupby(['site','t']).agg(GF=('FG_mean','median'),EC=('EC_mean','first'),PAR=('PAR','first')).reset_index().dropna(subset=['EC'])
e[['GF','EC']]*=1000   # nmol m-2 s-1
e['hour']=e.t.dt.hour; e['morn']=e.hour.between(6,9)
rows=[]
for s,g in e.groupby('site'):
    h=g.groupby('hour').agg(GFp=('GF',lambda x:(x>0).mean()),ECp=('EC',lambda x:(x>0).mean()),GFmed=('GF','median'),ECmed=('EC','median'),n=('GF','size'))
    m=g[g.morn]; o=g[~g.morn]
    # paired by timestamp: GF-EC difference in morning vs other hours
    dm=(m.GF-m.EC).median(); do=(o.GF-o.EC).median()
    rows.append(dict(site=s,n=len(g),GF_src_morn=(m.GF>0).mean(),GF_src_other=(o.GF>0).mean(),EC_src_morn=(m.EC>0).mean(),EC_src_other=(o.EC>0).mean(),
        GF_med_morn=m.GF.median(),GF_med_other=o.GF.median(),EC_med_morn=m.EC.median(),EC_med_other=o.EC.median(),GFminusEC_morn=dm,GFminusEC_other=do))
    h.round(2).to_csv(f'/home/claude/diel2/val_hour_{s}.csv')
    print(s); print(h.round(2).T.iloc[:,[0,3,5,6,7,8,9,10,12,15,18,21]].to_string())
R=pd.DataFrame(rows); pd.set_option('display.width',250); print(R.round(3).T); R.round(4).to_csv('/home/claude/diel2/val_morning.csv',index=False)
e.to_pickle('/home/claude/diel2/val_ts.pkl')
