import pandas as pd, numpy as np
d=pd.read_pickle('ec_full.pkl'); y='FCH4_mgC_30min'
rng=np.random.default_rng(606); B=500
d['step_h']=d.groupby('SITE_ID').lst.transform(lambda x: x.diff().median().total_seconds()/3600)
mt=d.groupby(['SITE_ID','Year','month']).agg(n_rec=('gapfilled','size'),step_h=('step_h','first'),n_obs=('obs','sum'),mean_rate=('gapfilled','mean'),season=('season','first'),
    T=('Tair','mean'),V=('VSWC','mean'),Vd=('VSWC_deep','mean')).reset_index()
mt['slots']=pd.to_datetime(dict(year=mt.Year,month=mt.month,day=1)).dt.days_in_month*48
mt=mt[mt.n_rec*mt.step_h*2>=0.9*mt.slots]   # complete months only
mt['n_hh']=mt.slots; mt['budget']=mt.mean_rate*mt.slots
mt['f_obs']=mt.n_obs/mt.n_rec; mt['g']=mt.budget/1000
# months of the year never observed at the site (gap-fill unconstrained by that site's own data)
seen=d[d.obs].groupby('SITE_ID').month.unique().to_dict()
mt['month_observed_at_site']=[m in seen.get(si,[]) for si,m in zip(mt.SITE_ID,mt.month)]
# 06c-style: day-block bootstrap of observed + month-block bootstrap of site OOB residual means
dd=d[d.obs].groupby(['SITE_ID','Year','month','season','Date'])[y].agg(['sum','size']).reset_index()
dd['dm']=dd['sum']/dd['size']
pool=dd.assign(dev=dd.dm-dd.groupby(['SITE_ID','season']).dm.transform('mean')).groupby(['SITE_ID','season']).dev.apply(np.array).to_dict()
rm=d[d.residual.notna()].groupby(['SITE_ID','Year','month']).residual.agg(['mean','size']).reset_index(); rm=rm[rm['size']>=48]
rm['c']=rm['mean']-rm.groupby('SITE_ID')['mean'].transform('mean'); rpool=rm.groupby('SITE_ID').c.apply(np.array).to_dict(); allr=rm.c.values
ddg={k:v for k,v in dd.groupby(['SITE_ID','Year','month'])}
lw=[];up=[]
for r in mt.itertuples():
    days=ddg.get((r.SITE_ID,r.Year,r.month)); dobs=np.zeros(B)
    if r.n_obs>0:
        if days is not None and len(days)>=3:
            S=days['sum'].values;n=days['size'].values;mu=S.sum()/n.sum()
            dobs=np.array([ (S[j].sum()/n[j].sum())-mu for j in (rng.integers(0,len(S),len(S)) for _ in range(B))])
        else:
            p=pool.get((r.SITE_ID,r.season)); nd=1 if days is None else len(days)
            if p is not None and len(p)>=3: dobs=np.array([rng.choice(p,nd).mean() for _ in range(B)])
    rp=rpool.get(r.SITE_ID); rp=rp if rp is not None and len(rp)>=3 else allr
    dres=rng.choice(rp,B); dm=(r.f_obs*dobs+(1-r.f_obs)*dres)*r.n_hh/1000
    q=np.quantile(dm,[0.025,0.975]); lw.append(r.g+q[0]); up.append(r.g+q[1])
mt['lwr']=lw; mt['upr']=up
mt['exchange_class']=np.where(mt.lwr>0,'Weak-source',np.where(mt.upr<0,'Weak-sink','Fluctuating'))
mt['src']=mt.g>0; mt['method']='EC'
mt.to_csv('ec_monthly.csv',index=False)
t=mt.groupby('SITE_ID').agg(months=('g','size'),sink=('src',lambda x:(~x).sum()),source=('src','sum'),median_obs_frac=('f_obs','median'),
   cls_sink=('exchange_class',lambda x:(x=='Weak-sink').sum()),cls_fluct=('exchange_class',lambda x:(x=='Fluctuating').sum()),cls_source=('exchange_class',lambda x:(x=='Weak-source').sum()),
   mean_annual_gC=('g',lambda x:x.mean()*12)).reset_index()
t['pct_source']=(100*t.source/t.months).round(0)
print(t.sort_values('pct_source').round(2).to_string(index=False)); print(t[['months','sink','source','cls_sink','cls_fluct','cls_source']].sum().to_dict())
