import pandas as pd,numpy as np
EXC=['KONA','US-JRn']
S=pd.read_csv('/home/claude/memo/sites_memo.csv'); S=S[~S.SITE_ID.isin(EXC)][['SITE_ID','method','EcoType','cls','flux','lat']]
n=pd.read_pickle('/home/claude/nd/neon_30min.pkl'); n=n[n.obs][['SITE_ID','lst','CH4_mgC_30min']].rename(columns={'CH4_mgC_30min':'f'})
e=pd.read_pickle('/home/claude/ec/ec_full.pkl'); e=e[e.obs].copy(); e['f']=e.FCH4_mgC_30min*(1800/e.res_s); e=e[['SITE_ID','lst','f']]
d=pd.concat([n,e]); d=d[d.SITE_ID.isin(S.SITE_ID)].dropna(subset=['f'])
d['nmol']=d.f*1e6/(12.011*1800)    # mg C per 30 min -> nmol C m-2 s-1
d['hour']=d.lst.dt.hour; d['month']=d.lst.dt.month; d['src']=d.f>0
d=d.merge(S,on='SITE_ID')
d[['SITE_ID','method','EcoType','cls','hour','month','nmol','src','lat']].to_pickle('hh.pkl')
print(len(d),d.SITE_ID.nunique()); print(d.groupby('method').SITE_ID.nunique()); print(S.cls.value_counts()); print(d.lat.min())
