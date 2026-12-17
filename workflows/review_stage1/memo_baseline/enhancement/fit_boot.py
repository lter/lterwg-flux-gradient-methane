import pandas as pd,numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
m=pd.read_pickle('/home/claude/enh_memo/monthly.pkl').dropna(subset=['flux','T','LAI_rel','reach']).reset_index(drop=True)
# soil-sink baseline: soil_sink_MeMo2 = MeMo v1.0 class value. (The pickle also holds a column named
# soil_sink_MeMo2 that was overwritten with the same MeMo values; it is not used. Real SMUD values are not used.)
def fT(T,q): return np.where(T<0,0.1,q**((T-15)/10))
LB=[0,0,0,1]; UB=[500,500,500,5]; X0=[10,2,10,2]   # a_wetland, c_root, c_wetplant, q10
def pred(p,d):
    a,c1,c2,q=p; f=fT(d['T'].values,q)
    W=a*d.wet_land.values*f; V=(c1*d.LAI_rel.values*d.reach.values+c2*d.LAI_rel.values*d.wet_land.values)*f
    return W,V
def fit(d):
    w=1/d.groupby('SITE_ID').flux.transform('size').values
    def res(p):
        W,V=pred(p,d); return np.sqrt(w)*(d.flux.values-(d.soil_sink_MeMo2.values+W+V))
    return least_squares(res,X0,bounds=(LB,UB),loss='soft_l1',f_scale=1.0).x
p0=fit(m); print('full fit a_wetland c_root c_wetplant q10:',np.round(p0,3))
W,V=pred(p0,m); m['pred']=m.soil_sink_MeMo2+W+V
s=m.groupby('SITE_ID').agg(cls=('cls','first'),obs=('flux','mean'),pred=('pred','mean'),S=('soil_sink_MeMo2','mean'))
s['resid']=s.obs-s.pred; s.to_csv('site_resid.csv')
print(s.groupby('cls')[['obs','S','pred','resid']].agg(['mean','median']).round(2))
rng=np.random.default_rng(3); groups=m.group.unique(); B=[]
for b in range(200):
    gs=rng.choice(groups,len(groups)); d=pd.concat([m[m.group==g].assign(SITE_ID=lambda x,b=k: x.SITE_ID+f'_{b}') for k,g in enumerate(gs)])
    B.append(fit(d))
B=np.array(B); np.save('boot_params.npy',B); np.save('full_params.npy',p0)
print('boot params 2.5/50/97.5:'); print(np.percentile(B,[2.5,50,97.5],axis=0).round(3))
