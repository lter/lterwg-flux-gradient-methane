import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu,spearmanr
sc=pd.read_csv('eco_scenes.csv')
V=['LST_sd','LST_iqr','cool2K','cool4K','water','ET_mean','ET_cv','ET_p90_p10']
s=sc.groupby('SITE_ID')[V].median(); s['n_scenes']=sc.groupby('SITE_ID').size()
st=pd.read_csv('/home/claude/site/site_table_wetness.csv')[['SITE_ID','method','EcoType','cls','flux']]
d=st.merge(s.reset_index(),on='SITE_ID'); d=d[d.n_scenes>=8]
d.to_csv('site_ecostress.csv',index=False)
print('sites with >=8 clear scenes:',len(d)); print(d.groupby('cls').size())
print(d.groupby('cls')[V].median().round(3).to_string())
def auc(x,v,a='weak source',b='weak sink'):
    A=x[x.cls==a][v].dropna(); B=x[x.cls==b][v].dropna()
    if len(A)<2 or len(B)<2: return np.nan,np.nan,len(A),len(B)
    u,p=mannwhitneyu(A,B); return u/len(A)/len(B),p,len(A),len(B)
rows=[]
for v in V:
    for sub,x in [('all',d),('GF',d[d.method=='GF']),('EC',d[d.method=='EC']),('forest',d[d.EcoType=='Forest']),('grass/shrub',d[d.EcoType!='Forest'])]:
        a,p,na,nb=auc(x,v); r,pr=spearmanr(x[v],x.flux,nan_policy='omit')
        rows.append(dict(var=v,subset=sub,AUC_weaksrc_gt_weaksink=a,p=p,n_src=na,n_sink=nb,rho_flux=r,p_rho=pr))
    a,p,na,nb=auc(d,v,'strong source','weak source'); rows.append(dict(var=v,subset='strong vs weak source',AUC_weaksrc_gt_weaksink=a,p=p,n_src=na,n_sink=nb))
r=pd.DataFrame(rows); pd.set_option('display.width',250); print(r.round(3).to_string()); r.to_csv('ecostress_class_tests.csv',index=False)
print(d[d.cls=='weak sink'][['SITE_ID','method','EcoType','n_scenes']+V].round(3).to_string())
