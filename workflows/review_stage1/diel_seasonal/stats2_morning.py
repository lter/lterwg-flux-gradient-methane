import pandas as pd,numpy as np,sys
from scipy.stats import wilcoxon
tag=sys.argv[1]; d=pd.read_pickle(f'hh_{tag}.pkl')
def tab(key):
    g=d.groupby(['SITE_ID','cls','method',key]).agg(n=('src','size'),p=('src','mean'),med=('nmol','median')).reset_index(); return g[g.n>=20]
H=tab('hour'); M=tab('month'); H.to_csv(f'site_hour_{tag}.csv',index=False); M.to_csv(f'site_month_{tag}.csv',index=False)
H['morn']=H.hour.between(6,9)
x=H.groupby(['SITE_ID','method','morn']).p.mean().unstack()
for m in ['GF','EC']:
    y=x.xs(m,level='method').dropna(); print(tag,m,len(y),'morning',round(y[True].mean(),3),'rest',round(y[False].mean(),3),'lower in morning',round((y[True]<y[False]).mean(),2),'p',f"{wilcoxon(y[True],y[False]).pvalue:.2g}")
pd.set_option('display.width',250)
print(H[H.method=='GF'].groupby(['cls','hour']).p.mean().unstack().round(2).iloc[:,[0,3,5,6,7,8,9,10,12,15,18,21]])
print(H[H.method=='GF'].groupby(['cls','hour']).med.mean().unstack().round(2).iloc[:,[0,3,5,6,7,8,9,10,12,15,18,21]])
H['dn']=np.where(H.hour.between(10,15),'day',np.where((H.hour>=22)|(H.hour<=3),'night',None))
z=H[H.method=='GF'].dropna(subset=['dn']).groupby(['SITE_ID','cls','dn']).p.mean().unstack().dropna()
for c in ['strong sink','weak sink','weak source','strong source']:
    y=z.xs(c,level='cls'); print(c,len(y),'day',round(y.day.mean(),2),'night',round(y.night.mean(),2),'p',round(wilcoxon(y.day,y.night).pvalue,3) if len(y)>5 else '')
print(M[M.method=='GF'].groupby(['cls','month']).p.mean().unstack().round(2))
