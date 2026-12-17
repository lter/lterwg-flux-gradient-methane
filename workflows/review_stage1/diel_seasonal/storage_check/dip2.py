import pandas as pd,numpy as np
from scipy.stats import spearmanr
d=pd.read_csv('30min_ch4_model_data.csv',usecols=['SITE_ID','hour','month','CH4_total_mgC_30min','CH4_gradient_mgC_30min','CH4_storage_mgC_30min','EcoType','canopyHeight_m','Latitude..degrees.'])
k=1e6/(12.011*1800); d['stor']=d.CH4_storage_mgC_30min*k
d['morn']=d.hour.between(7,10); d['night']=(d.hour>=22)|(d.hour<=3)
def site_stats(x):
    m=x[x.morn]; o=x[~x.morn]
    return pd.Series(dict(dip_tot=(o.CH4_total_mgC_30min>0).mean()-(m.CH4_total_mgC_30min>0).mean(),
        dip_grad=(o.CH4_gradient_mgC_30min>0).mean()-(m.CH4_gradient_mgC_30min>0).mean(),
        stor_morn=m.stor.median(),n=len(m)))
s=d.groupby(['SITE_ID','EcoType']).apply(site_stats).reset_index()
ch=d.groupby('SITE_ID').canopyHeight_m.first(); s['canopy']=s.SITE_ID.map(ch)
s=s[s.n>=50]
print(s.groupby('EcoType')[['dip_tot','dip_grad','stor_morn']].median().round(3), s.groupby('EcoType').size())
print('rho canopy vs dip_tot',spearmanr(s.canopy,s.dip_tot,nan_policy='omit'))
print('rho canopy vs stor_morn',spearmanr(s.canopy,s.stor_morn,nan_policy='omit'))
print('rho stor_morn vs dip_tot',spearmanr(s.stor_morn,s.dip_tot))
print('sites with total dip>0.05',(s.dip_tot>0.05).mean().round(2),' gradient dip>0.05',(s.dip_grad>0.05).mean().round(2))
# leaf-off winter at forests north of 35N
f=d[(d.EcoType=='Forest')&(d['Latitude..degrees.']>35)]
for nm,mm in [('DJF',[12,1,2]),('JJA',[6,7,8])]:
    x=f[f.month.isin(mm)]
    t=x.groupby(['SITE_ID']).apply(site_stats); t=t[t.n>=20]
    print(nm,'forest sites',len(t),t[['dip_tot','dip_grad','stor_morn']].median().round(3).to_dict())
s.to_csv('/tmp/dip_by_site.csv',index=False)
