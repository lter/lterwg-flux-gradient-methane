import pandas as pd, numpy as np, glob, os
from scipy.stats import spearmanr, wilcoxon
from sklearn.metrics import roc_auc_score
fs=[f for f in glob.glob('neon/swc/*.csv') if os.path.getsize(f)>10]
rows=[]
for f in fs:
    s,ym=os.path.basename(f)[:-4].split('_'); d=pd.read_csv(f,dtype={'HOR':str,'VER':str})
    d['SITE_ID']=s; d['Year']=int(ym[:4]); d['month']=int(ym[5:7]); rows.append(d)
d=pd.concat(rows); d['HV']=d.HOR.astype(int).astype(str)+'.'+d.VER.astype(str)
# depths from latest positions file per site
pos=[]
for s in d.SITE_ID.unique():
    pf=sorted(glob.glob(f'neon/pos/{s}_*.csv'))
    if not pf: continue
    p=pd.read_csv(pf[-1]); p['HV']=p['HOR.VER'].map(lambda x: f"{int(float(x))}.{str(x).split('.')[1].ljust(3,'0')}")
    p=p.drop_duplicates('HV',keep='last'); p['SITE_ID']=s; pos.append(p[['SITE_ID','HV','zOffset']])
pos=pd.concat(pos)
d=d.merge(pos,on=['SITE_ID','HV'],how='left'); d['depth_m']=-d.zOffset
mon=d.groupby(['SITE_ID','Year','month','HOR','VER','depth_m']).agg(swc=('mean','mean'),ndays=('mean','size')).reset_index()
mon=mon[mon.ndays>=10]
# per site: deepest and shallowest level (by VER rank, consistent across plots)
mon['VERi']=mon.VER.astype(int)
vmax=mon.groupby('SITE_ID').VERi.transform('max'); vmin=mon.groupby('SITE_ID').VERi.transform('min')
deep=mon[mon.VERi==vmax].groupby(['SITE_ID','Year','month']).agg(deep=('swc','mean'),deep_depth=('depth_m','mean')).reset_index()
shal=mon[mon.VERi==vmin+1].groupby(['SITE_ID','Year','month']).swc.mean().rename('shallow').reset_index()
prof=mon.groupby(['SITE_ID','Year','month']).swc.mean().rename('profile').reset_index()
w=deep.merge(shal,on=['SITE_ID','Year','month'],how='outer').merge(prof,on=['SITE_ID','Year','month'],how='outer')
m=pd.read_csv('neon_month_sign.csv').merge(w,on=['SITE_ID','Year','month'],how='left')
m['grad']=m.deep-m.shallow
print("site-months with NEON deep SWC:",m.deep.notna().sum(),"of",len(m),"; sites:",m.dropna(subset=['deep']).SITE_ID.nunique())
print(m.groupby('SITE_ID').deep_depth.first().describe().round(2).to_dict())
for v in ['deep','shallow','profile','grad']:
    m[v+'_z']=(m[v]-m.groupby('SITE_ID')[v].transform('mean'))/m.groupby('SITE_ID')[v].transform('std')
    a=[]
    for s,g in m.dropna(subset=[v+'_z']).groupby('SITE_ID'):
        if g.src.sum()>=5 and (~g.src).sum()>=5: a.append(roc_auc_score(g.src,g[v+'_z']))
    a=np.array(a); print(f"within-site AUC {v:8s}: median {np.median(a):.2f}, n={len(a)}, >0.5: {(a>0.5).sum()}, Wilcoxon p={wilcoxon(a-0.5).pvalue:.3f}")
m['q']=m.groupby('SITE_ID').deep.transform(lambda x: pd.qcut(x.rank(method='first'),5,labels=False) if x.notna().sum()>=10 else x*np.nan)
print("% source by within-site NEON deep-SWC quintile:",(m.groupby('q').src.mean()*100).round(1).to_dict())
s=m.groupby('SITE_ID').agg(src=('src','mean'),deep=('deep','mean'),shallow=('shallow','mean'),grad=('grad','mean'),
    wet_frac=('deep',lambda x:(x>0.40).mean()),depth=('deep_depth','mean')).dropna(subset=['deep'])
for v in ['deep','shallow','grad','wet_frac','depth']: print(f"site rho({v}, source share)= %.2f p=%.3f"%spearmanr(s[v],s.src))
s['grp']=pd.cut(s.src,[-0.01,0.33,0.67,1],labels=['mostly sink','mixed','mostly source'])
print(s.groupby('grp',observed=True)[['deep','shallow','grad','wet_frac','depth']].median().round(3))
print(s.sort_values('src').round(2).to_string())
m.to_csv('month_sign_neon_swc.csv',index=False); s.to_csv('site_neon_swc.csv')
