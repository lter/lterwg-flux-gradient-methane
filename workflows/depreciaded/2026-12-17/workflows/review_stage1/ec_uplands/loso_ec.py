import pandas as pd,numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, balanced_accuracy_score
F='/home/claude/fx/'
n=pd.read_csv(F+'neon_month_sign.csv'); a=pd.read_csv(F+'NEON_scale_annual_budget_summary.csv')[['SITE_ID','MAP','MAT']].drop_duplicates('SITE_ID')
n=n.merge(a,on='SITE_ID')[['SITE_ID','EcoType','Year','month','T','V','MAP','MAT','src']]
n['method']='GF'; n['flagged']=False; n['tundra']=False; n['fobs']=np.nan
e=pd.read_csv('ec_monthly.csv'); e=e[e.month_observed_at_site&(e.f_obs>=0.10)]
st=pd.read_csv('ec_sites.csv')
clim=[]
for r in st.itertuples():
    x=pd.read_csv(f'era5_{r.SITE_ID}.csv',parse_dates=['time']); yrs=x.time.dt.year.nunique()
    clim.append(dict(SITE_ID=r.SITE_ID,MAP=x.precipitation.sum()/yrs,MAT=x.temperature_2m.mean(),EcoType=r.EcoType,
                     flagged=isinstance(r.flag,str),tundra=isinstance(r.group,str)))
clim=pd.DataFrame(clim); clim.to_csv('ec_site_climate.csv',index=False)
e=e.merge(clim,on='SITE_ID'); e['src']=e.budget>0; e['fobs']=e.f_obs
e=e[['SITE_ID','EcoType','Year','month','T','V','MAP','MAT','src','flagged','tundra','fobs','exchange_class']]; e['method']='EC'
m=pd.concat([n,e],ignore_index=True)
m['AI']=np.where(m.MAT>-9,m.MAP/(m.MAT+10),np.nan)
drop=m[~(np.isfinite(m.AI)&(m.AI>=15))].SITE_ID.unique()
print('dropped (AI<15 or MAT<=-9):',sorted(drop))
m=m[np.isfinite(m.AI)&(m.AI>=15)&m['T'].notna()&m.V.notna()].copy()
print(m.groupby('method').agg(sites=('SITE_ID','nunique'),months=('src','size'),sink=('src',lambda x:(~x).sum())))
def rf(): return RandomForestClassifier(n_estimators=400,min_samples_leaf=20,max_depth=8,max_samples=0.7,class_weight='balanced',n_jobs=-1,random_state=42)
res=[]
def run(d,v,label):
    d=d.reset_index(drop=True); y=d.src.astype(int).values; s=d.SITE_ID.values; meth=d.method.values
    X=pd.get_dummies(d[['EcoType']+v],columns=['EcoType']).astype(float).values; p=np.zeros(len(y))
    for site in np.unique(s):
        te=s==site; p[te]=rf().fit(X[~te],y[~te]).predict_proba(X[te])[:,1]
    out={'set':label,'sites':len(np.unique(s)),'months':len(y),'AUC_all':roc_auc_score(y,p),'bal_acc':balanced_accuracy_score(y,(p>=.5).astype(int))}
    for mm in ['GF','EC']:
        k=meth==mm; out['AUC_'+mm]=roc_auc_score(y[k],p[k]) if k.sum() and len(set(y[k]))==2 else np.nan
    g=pd.DataFrame({'s':s,'y':y,'p':p}).groupby('s').mean(); out['site_r']=np.corrcoef(g.y,g.p)[0,1]
    w=[roc_auc_score(gg.y,gg.p) for _,gg in pd.DataFrame({'s':s,'y':y,'p':p}).groupby('s') if gg.y.sum()>=3 and (1-gg.y).sum()>=3]
    out['within_site_AUC']=np.median(w); res.append(out); print({k:(round(v,3) if isinstance(v,float) else v) for k,v in out.items()},flush=True)
    d=d.copy(); d['p']=p; return d
cv=['T','V','MAP','MAT','AI']
run(m[m.method=='GF'],cv,'NEON GF only')
full=run(m,cv,'NEON GF + all EC')
run(m[~m.flagged],cv,'NEON GF + unflagged EC')
run(m[~m.tundra],cv,'NEON GF + EC, no tundra/permafrost')
# EC alone
run(m[m.method=='EC'],cv,'EC only')
# method as predictor (diagnostic: does method explain sign?)
mm=m.copy(); mm['isEC']=(mm.method=='EC').astype(float); run(mm,cv+['isEC'],'GF+EC with method flag')
pd.DataFrame(res).round(3).to_csv('loso_ec_results.csv',index=False)
full.to_csv('combined_months_ec.csv',index=False)
g=full.groupby(['SITE_ID','method','EcoType']).agg(months=('src','size'),pct_source=('src','mean'),pred=('p','mean'),MAT=('MAT','first'),MAP=('MAP','first'),tundra=('tundra','first'),flagged=('flagged','first')).reset_index()
g.to_csv('site_summary_ec_gf.csv',index=False)
