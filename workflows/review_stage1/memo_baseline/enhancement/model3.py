import pandas as pd,numpy as np,warnings; warnings.filterwarnings('ignore')
from scipy.optimize import least_squares
from scipy.stats import spearmanr,pearsonr,mannwhitneyu
from sklearn.ensemble import RandomForestRegressor
m=pd.read_pickle('/home/claude/enh_memo/monthly.pkl').dropna(subset=['flux','T','sat_rz','LAI_rel','reach']).reset_index(drop=True)
# soil-sink baseline: soil_sink_MeMo2 = MeMo v1.0 class value. (The pickle also holds a column named
# soil_sink_MeMo2 that was overwritten with the same MeMo values; it is not used. Real SMUD values are not used.)
m['w']=1/m.groupby('SITE_ID').flux.transform('size')
def fT(T,q10): return np.where(T<0,0.1,q10**((T-15)/10))
NAMES=['a_wetland','b_sat','sat0','c_root','c_wetplant','d_vertisol','q10','e_productivity']
LB=[0,0,0.3,0,0,0,1,0]; UB=[500,500,1.0,500,500,50,5,50]; X0=[10,2,0.6,2,10,1,2,0.5]
def terms(p,d,use):
    a,b,s0,c1,c2,dv,q,e=p; f=fT(d['T'].values,q); ex=np.maximum(0,d.sat_rz.values-s0)
    W=(a*d.wet_land.values+(b*ex if use.get('sat',1) else 0))*f if use['wet'] else 0*f
    P=(c1*d.LAI_rel.values*d.reach.values+c2*d.LAI_rel.values*d.wet_land.values)*f if use['plant'] else 0*f
    V=(dv*d.vertisol.values if use['soil'] else 0*f)+(e*d.GPP_gC.fillna(d.GPP_gC.median()).values/1000 if use.get('prod',0) else 0*f)
    return d.soil_sink_MeMo2.values,W,P,V
def fit(d,use):
    def res(p):
        S,W,P,V=terms(p,d,use); return np.sqrt(d.w.values)*(d.flux.values-(S+W+P+V))
    return least_squares(res,X0,bounds=(LB,UB),loss='soft_l1',f_scale=1.0).x
DES={'Soil + wetland + plant + productivity':dict(wet=1,sat=0,plant=1,soil=0,prod=1),'Soil + productivity':dict(wet=0,sat=0,plant=0,soil=0,prod=1),'Soil sink only':None,'Soil + wetland':dict(wet=1,sat=0,plant=0,soil=0),'Soil + wetland + plant':dict(wet=1,sat=0,plant=1,soil=0),'Soil + wetland + plant + Vertisol':dict(wet=1,sat=0,plant=1,soil=1),'Soil + wetness':dict(wet=1,plant=0,soil=0),'Soil + plant transport':dict(wet=0,plant=1,soil=0),
     'Soil + wetness + plant':dict(wet=1,plant=1,soil=0),'Soil + wetness + plant + Vertisol':dict(wet=1,plant=1,soil=1)}
pred={k:np.full(len(m),np.nan) for k in DES}; pred['Ecotype mean']=np.full(len(m),np.nan); pred['Random forest (same inputs)']=np.full(len(m),np.nan)
F=['soil_sink_MeMo2','T','sat_rz','wet_land','LAI_rel','reach','vertisol','GPP_gC']
for g in m.group.unique():
    te=m.group==g; tr=~te
    for k,use in DES.items():
        if use is None: pred[k][te]=m.soil_sink_MeMo2[te]; continue
        p=fit(m[tr],use); S,W,P,V=terms(p,m[te],use); pred[k][te]=S+W+P+V
    site=m[tr].groupby('SITE_ID').agg(flux=('flux','mean'),EcoType=('EcoType','first')); em=site.groupby('EcoType').flux.mean()
    pred['Ecotype mean'][te]=m[te].EcoType.map(em).fillna(site.flux.mean())
    rf=RandomForestRegressor(300,min_samples_leaf=20,random_state=0,n_jobs=-1).fit(m[tr][F].fillna(0),m[tr].flux,sample_weight=m[tr].w)
    pred['Random forest (same inputs)'][te]=rf.predict(m[te][F].fillna(0))
out=[]
obs=m.groupby('SITE_ID').agg(flux=('flux','mean'),cls=('cls','first'),method=('method','first'))
for k,v in pred.items():
    s=obs.join(m.assign(p=v).groupby('SITE_ID').p.mean())
    wk=s[s.cls.isin(['weak sink','weak source'])]
    a=wk[wk.cls=='weak source'].p; b=wk[wk.cls=='weak sink'].p; auc=mannwhitneyu(a,b)[0]/len(a)/len(b)
    out.append(dict(model=k,r_asinh=pearsonr(np.arcsinh(s.flux),np.arcsinh(s.p))[0],rho=spearmanr(s.flux,s.p)[0],
        MAE_all=np.mean(abs(s.flux-s.p)),MedAE_all=np.median(abs(s.flux-s.p)),MAE_weak=np.mean(abs(wk.flux-wk.p)),
        rho_weak=spearmanr(wk.flux,wk.p)[0],AUC_weaksrc_vs_weaksink=auc,
        monthly_rho=spearmanr(m.flux,v,nan_policy='omit')[0]))
    s.to_csv(f"loso_site_{k.split('(')[0].strip().replace(' + ','_').replace(' ','_')}.csv")
R=pd.DataFrame(out); pd.set_option('display.width',250); print(R.round(3).to_string()); R.to_csv('enhancement_loso_v3.csv',index=False)
# full fit, parameters and decomposition
use=DES['Soil + wetland + plant + productivity']; p=fit(m,use); print(dict(zip(NAMES,np.round(p,3))))
S,W,P,V=terms(p,m,use); m['S'],m['W'],m['P'],m['V'],m['pred']=S,W,P,V,S+W+P+V
dec=m.groupby('SITE_ID').agg(cls=('cls','first'),method=('method','first'),obs=('flux','mean'),S=('S','mean'),W=('W','mean'),P=('P','mean'),V=('V','mean'),pred=('pred','mean'))
dec.to_csv('fullfit_site_decomposition_prod.csv')
print(dec.groupby('cls')[['obs','S','W','P','V','pred']].mean().round(2))
pd.Series(dict(zip(NAMES,p))).to_csv('fullfit_params_prod.csv')
# parameter stability across LOSO folds
