import pandas as pd,numpy as np
from scipy.stats import spearmanr,kruskal
d=pd.read_pickle('/home/claude/nd/alldays.pkl'); d=d[d.obs_day & d.flux.notna()]
d=d[~d.SITE_ID.isin(['KONA','US-JRn'])]
s=pd.read_csv('/home/claude/site/site_classes.csv'); s=s[~s.SITE_ID.isin(['KONA','US-JRn'])]
print('obs days',len(d),'sites',d.SITE_ID.nunique())
d['src']=d.flux>0
g=d.groupby('SITE_ID').agg(n=('flux','size'),p=('src','mean'),dmean=('flux','mean'),
  mS=('flux',lambda x:x[x>0].mean()),mK=('flux',lambda x:x[x<=0].mean()))
g=g.join(s.set_index('SITE_ID')[['cls','EcoType','method','flux']]).dropna(subset=['cls'])
g.to_csv('site_daystats.csv')
print(g.groupby('cls')[['n','p','mS','mK','dmean']].median().round(2))
print('sites with both src and sink days',(g.p.between(0.0001,0.9999)).mean(), g.p.min(),g.p.max())
# switches
d=d.sort_values(['SITE_ID','day'])
def sw(x):
    x=x.set_index('day').src; cons=(x.index.to_series().diff().dt.days==1)
    ch=(x!=x.shift())&cons; return pd.Series({'switch_per_100cons':100*ch.sum()/max(cons.sum(),1)})
S=d.groupby('SITE_ID').apply(sw); g=g.join(S)
print('switches per 100 consecutive days, median by cls', g.groupby('cls').switch_per_100cons.median().round(1).to_dict(), 'overall',g.switch_per_100cons.median().round(1))
# runs
def runs(x):
    x=x.set_index('day').src; br=(x!=x.shift())|(x.index.to_series().diff().dt.days!=1); r=br.cumsum()
    L=x.groupby(r).agg(['size','first']); return pd.Series({'run_src':L[L['first']]['size'].mean(),'run_snk':L[~L['first']]['size'].mean()})
R=d.groupby('SITE_ID').apply(runs); g=g.join(R)
print('mean run length days by cls'); print(g.groupby('cls')[['run_src','run_snk']].median().round(2))
# frequency vs magnitude
r=lambda a,b: spearmanr(a,b)[0]
for nm,sub in [('all',g),('weak',g[g.cls.str.startswith('weak')])]:
    print(nm,len(sub),'rho(siteflux,p)',round(r(sub.flux,sub.p),2),'rho(flux,mS)',round(r(sub.flux,sub.mS),2),'rho(flux,mK)',round(r(sub.flux,sub.mK),2))
    mS0,mK0=sub.mS.median(),sub.mK.median(); p0=sub.p.median()
    freq=sub.p*mS0+(1-sub.p)*mK0; mag=p0*sub.mS+(1-p0)*sub.mK
    print('   dmean R2 freq-only',round(np.corrcoef(freq,sub.dmean)[0,1]**2,2),'mag-only',round(np.corrcoef(mag,sub.dmean)[0,1]**2,2),
          ' sign agreement with site sign: freq',round(((freq>0)==(sub.flux>0)).mean(),2),'mag',round(((mag>0)==(sub.flux>0)).mean(),2),'p>0.5',round(((sub.p>0.5)==(sub.flux>0)).mean(),2))
# weak sites: are source-day and sink-day magnitudes different between weak-source and weak-sink sites?
from scipy.stats import mannwhitneyu
w=g[g.cls.str.startswith('weak')]
for v in ['p','mS','mK']:
    a=w[w.cls=='weak source'][v];b=w[w.cls=='weak sink'][v]
    print(v,'weak src med',round(a.median(),2),'weak sink med',round(b.median(),2),'MW p',round(mannwhitneyu(a,b).pvalue,4), 'AUC',round(mannwhitneyu(a,b).statistic/len(a)/len(b),2))
# ecosystem
print(pd.crosstab(g.EcoType,g.cls,margins=True))
print(g.groupby('EcoType').p.agg(['median','count']).round(2)); print('KW p by ecotype',kruskal(*[x.p for _,x in g.groupby('EcoType') if len(x)>2]).pvalue)
# year-to-year persistence
d['Year']=pd.to_datetime(d.day).dt.year
y=d.groupby(['SITE_ID','Year']).agg(n=('src','size'),p=('src','mean'),fm=('flux','mean')).reset_index(); y=y[y.n>=30]
y=y.join(g[['cls','p']].rename(columns={'p':'p_site'}),on='SITE_ID')
multi=y.groupby('SITE_ID').filter(lambda x:len(x)>=2)
# ICC via variance components
gm=multi.groupby('SITE_ID').p
between=gm.mean().var(); within=gm.var().mean()
print('site-years',len(multi),'sites',multi.SITE_ID.nunique(),'ICC p',round(between/(between+within),2))
multi=multi.copy(); multi['yr_major_src']=multi.p>0.5; multi['site_major_src']=multi.p_site>0.5
print('site-years with same majority as site',round((multi.yr_major_src==multi.site_major_src).mean(),2))
# lag-1 correlation
multi=multi.sort_values(['SITE_ID','Year']); multi['p_next']=multi.groupby('SITE_ID').p.shift(-1)
z=multi.dropna(subset=['p_next']); print('year-to-year rho of p',round(r(z.p,z.p_next),2),'n pairs',len(z))
g.to_csv('site_daystats.csv')
