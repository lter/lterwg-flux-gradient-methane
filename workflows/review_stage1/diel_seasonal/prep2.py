import pandas as pd,numpy as np
EXC=['KONA','US-JRn']
S=pd.read_csv('/home/claude/memo/sites_memo.csv'); S=S[~S.SITE_ID.isin(EXC)][['SITE_ID','method','EcoType','cls','flux','lat']]
g=pd.read_csv('gf_components.csv.gz',parse_dates=['lst'])
print(len(g), g.CH4_total_mgC_30min.isna().sum())
e=pd.read_pickle('/home/claude/ec/ec_full.pkl'); e=e[e.obs].copy(); e['f']=e.FCH4_mgC_30min
out={}
for comp in ['CH4_gradient_mgC_30min','CH4_storage_mgC_30min','CH4_total_mgC_30min']:
    n=g[['SITE_ID','lst',comp]].rename(columns={comp:'f'})
    d=pd.concat([n,e[['SITE_ID','lst','f']]]); d=d[d.SITE_ID.isin(S.SITE_ID)].dropna(subset=['f'])
    d['nmol']=d.f*1e6/(12.011*1800); d['hour']=d.lst.dt.hour; d['month']=d.lst.dt.month; d['src']=d.f>0
    d=d.merge(S,on='SITE_ID'); tag=comp.split('_')[1]
    d[['SITE_ID','method','EcoType','cls','hour','month','nmol','src','lat']].to_pickle(f'hh_{tag}.pkl'); print(tag,len(d),d.groupby('method').SITE_ID.nunique().to_dict())
