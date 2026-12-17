import pandas as pd,numpy as np
rng=np.random.default_rng(5)
A=pd.read_pickle('alldays.pkl')
d=A[A.n_obs>0][['SITE_ID','method','Year','month','flux','n_obs']].copy(); d['sum']=d.flux*d.n_obs
rows=[]
for (s,mth,y,m),g in d.groupby(['SITE_ID','method','Year','month']):
    if len(g)<5 or g.n_obs.sum()<30: continue
    S=g['sum'].values; N=g.n_obs.values; idx=rng.integers(0,len(g),(500,len(g)))
    b=S[idx].sum(1)/N[idx].sum(1); lo,hi=np.percentile(b,[2.5,97.5]); mean=S.sum()/N.sum()
    rows.append(dict(SITE_ID=s,method=mth,Year=y,month=m,days=len(g),n_hh=N.sum(),mean=mean,lwr=lo,upr=hi,
        cls='Weak-source' if lo>0 else ('Weak-sink' if hi<0 else 'Fluctuating')))
r=pd.DataFrame(rows); r.to_csv('obs_month_class.csv',index=False)
print(pd.crosstab(r.method,r.cls,margins=True))
s=r.groupby(['method','SITE_ID']).cls.apply(lambda x:(x=='Fluctuating').mean()); print(s.groupby('method').describe().round(2))
