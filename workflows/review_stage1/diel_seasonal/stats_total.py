import pandas as pd,numpy as np
from scipy.stats import wilcoxon
d=pd.read_pickle('hh.pkl')
CL=['strong sink','weak sink','weak source','strong source']
def site_tab(key):
    g=d.groupby(['SITE_ID','cls','method',key]).agg(n=('src','size'),p=('src','mean'),med=('nmol','median')).reset_index()
    return g[g.n>=20]
H=site_tab('hour'); M=site_tab('month')
H.to_csv('site_hour.csv',index=False); M.to_csv('site_month.csv',index=False)
for nm,T,k in [('hour',H,'hour'),('month',M,'month')]:
    c=T.groupby(['cls',k]).agg(p=('p','mean'),pse=('p','sem'),med=('med','mean'),mse=('med','sem'),ns=('SITE_ID','nunique')).reset_index()
    c.to_csv(f'class_{nm}.csv',index=False)
# per-site day/night
H['dn']=np.where(H.hour.between(10,15),'day',np.where((H.hour>=22)|(H.hour<=3),'night',None))
dn=H.dropna(subset=['dn']).groupby(['SITE_ID','cls','method','dn']).agg(p=('p','mean'),med=('med','mean')).unstack('dn').dropna()
print('Day vs night (site means; p = share of source half-hours; med nmol m-2 s-1)')
for c in CL:
    x=dn.xs(c,level='cls')
    w=wilcoxon(x[('p','day')],x[('p','night')]) if len(x)>5 else None
    print(f"{c:14s} n={len(x):2d} p_day {x[('p','day')].mean():.2f} p_night {x[('p','night')].mean():.2f} med_day {x[('med','day')].mean():.2f} med_night {x[('med','night')].mean():.2f} sites day<night {(x[('p','day')]<x[('p','night')]).mean():.0%} wilcoxon p {w.pvalue if w else np.nan:.3f}")
    for m in ['GF','EC']:
        try:
            y=x.xs(m,level='method'); print(f"    {m} n={len(y)} p_day {y[('p','day')].mean():.2f} p_night {y[('p','night')].mean():.2f}")
        except KeyError: pass
# amplitudes
for nm,T,k in [('diel',H,'hour'),('seasonal',M,'month')]:
    a=T.groupby(['SITE_ID','cls']).p.agg(lambda v:v.max()-v.min()).reset_index()
    print(nm,'within-site range of source share, median by class:',a.groupby('cls').p.median().round(2).to_dict())
c=pd.read_csv('class_hour.csv'); print(c.groupby('cls').p.agg(['min','max','idxmin']).round(2))
for cl in CL:
    cc=c[c.cls==cl]; print(cl,'min hour',int(cc.loc[cc.p.idxmin(),'hour']),'max hour',int(cc.loc[cc.p.idxmax(),'hour']), 'p range',round(cc.p.min(),2),round(cc.p.max(),2),'med range',round(cc.med.min(),2),round(cc.med.max(),2),'min med hour',int(cc.loc[cc.med.idxmin(),'hour']))
m=pd.read_csv('class_month.csv')
for cl in CL:
    cc=m[m.cls==cl]; print(cl,'month p',cc.p.round(2).tolist(),'ns',cc.ns.min(),cc.ns.max())
print(H.groupby('cls').SITE_ID.nunique(), M.groupby('cls').SITE_ID.nunique())
