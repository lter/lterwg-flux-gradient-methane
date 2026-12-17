import warnings; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np,glob,os
from scipy.stats import wilcoxon,spearmanr,mannwhitneyu
from sklearn.metrics import roc_auc_score
U='/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/review_stage1/tower_le/'
co=pd.read_csv('/home/claude/nd/site_groups_25km.csv')[['SITE_ID','lat','lon']]
cls=pd.read_csv('/home/claude/matrix_memo/matrix_site_data.csv')[['SITE_ID','cls','flux','method']]
weak=cls[cls.cls.isin(['weak sink','weak source'])]
# ---------- half-hourly tower + CH4 ----------
hh=[]
ec=pd.read_pickle('/home/claude/ec/ec_full.pkl'); ec=ec[ec.SITE_ID.isin(weak.SITE_ID)&ec.obs][['SITE_ID','lst','FCH4_mgC_30min','res_s']]
ec['ch4']=ec.FCH4_mgC_30min
for f in glob.glob(U+'*_LE.csv.gz'):
    s=os.path.basename(f).split('_')[0]
    if s not in set(weak.SITE_ID): continue
    t=pd.read_csv(f); t['lst']=pd.to_datetime(t.TIMESTAMP_START.astype('int64').astype(str),format='%Y%m%d%H%M')
    co2='NEE' if 'NEE' in t and t.NEE.notna().sum()>0.5*t.get('FC',t.NEE).notna().sum() else 'FC'
    t=t.rename(columns={co2:'CO2'}); t['SITE_ID']=s
    keep=['SITE_ID','lst','LE','CO2','SW_IN']+(['GPP'] if 'GPP' in t else [])
    t=t[[c for c in keep if c in t]]
    hh.append(t.merge(ec[ec.SITE_ID==s][['SITE_ID','lst','ch4']],on=['SITE_ID','lst'],how='left').assign(method='EC'))
nn=pd.read_pickle('/home/claude/nd/neon_30min.pkl'); nn=nn[nn.SITE_ID.isin(weak.SITE_ID)]
nn['utc']=pd.to_datetime(nn['time.rounded'],utc=True); nn['ch4']=np.where(nn.obs,nn.CH4_mgC_30min,np.nan)
for f in glob.glob('*_LE.csv.gz'):
    s=f.split('_')[0]
    if s not in set(weak.SITE_ID): continue
    t=pd.read_csv(f); t['utc']=pd.to_datetime(t.utc,utc=True)
    t['CO2']=t.NEE.where(t.NEE.notna(),t.FC) if 'NEE' in t else t.FC
    d=nn[nn.SITE_ID==s][['SITE_ID','utc','lst','ch4']].merge(t[['utc','LE','CO2','SW_IN']],on='utc',how='left')
    hh.append(d.drop(columns='utc').assign(method='GF'))
H=pd.concat(hh,ignore_index=True); H['day']=H.lst.dt.floor('D')
H['isday']=H.SW_IN>50; H['isnight']=H.SW_IN<5
H.to_pickle('weak_tower_halfhourly_v71.pkl')
print('half-hours',len(H),'sites',H.SITE_ID.nunique(),H.groupby('method').SITE_ID.nunique().to_dict(),'with LE',H.LE.notna().sum(),'pairs CH4+LE',(H.LE.notna()&H.ch4.notna()).sum())
# ---------- daily tower variables ----------
def agg(g):
    return pd.Series(dict(LE_day=g.LE.mean() if g.LE.notna().sum()>=12 else np.nan,
        LE_daytime=g.loc[g.isday,'LE'].mean() if g.loc[g.isday,'LE'].notna().sum()>=6 else np.nan,
        uptake_daytime=-g.loc[g.isday,'CO2'].mean() if g.loc[g.isday,'CO2'].notna().sum()>=6 else np.nan,
        resp_night=g.loc[g.isnight,'CO2'].mean() if g.loc[g.isnight,'CO2'].notna().sum()>=4 else np.nan,
        GPP=g.GPP.mean() if 'GPP' in g and g.GPP.notna().sum()>=24 else np.nan))
D=H.groupby(['SITE_ID','method','day']).apply(agg).reset_index().sort_values(['SITE_ID','day'])
V=['LE_day','LE_daytime','uptake_daytime','resp_night','GPP']
for v in V:
    g=D.groupby('SITE_ID')[v]
    D[v+'_anom']=D[v]-g.transform(lambda x:x.rolling(15,center=True,min_periods=5).mean())
    for L in [1,2,3]: D[f'{v}_anom_lag{L}']=D.groupby('SITE_ID')[v+'_anom'].shift(L)
D.to_csv('weak_tower_daily_v71.csv.gz',index=False)
# ---------- merge with CH4 day classes ----------
W=pd.read_pickle('/home/claude/site/daily_wetness.pkl')[['SITE_ID','day','flux_d','day_class','site_class','obs_day','method']]
W['day']=pd.to_datetime(W.day)
M=W[W.obs_day&W.flux_d.notna()].merge(D.drop(columns='method'),on=['SITE_ID','day'],how='inner')
M=M[M.site_class.isin(['weak-sink-site','weak-source-site'])]
wd=M[M.day_class.isin(['weak-sink-day','weak-source-day'])].copy(); wd['src']=(wd.day_class=='weak-source-day').astype(int)
print('CH4 days with tower data: all',len(M),'weak days',len(wd),'sites',wd.SITE_ID.nunique(),wd.groupby('method').SITE_ID.nunique().to_dict())
vars_=[c for c in D.columns if any(c.startswith(v) for v in V)]
rows=[]
for meth in ['all','GF','EC']:
    d=wd if meth=='all' else wd[wd.method==meth]
    for v in vars_:
        dd=d.dropna(subset=[v])
        a=pd.Series({s:roc_auc_score(g.src,g[v]) for s,g in dd.groupby('SITE_ID') if g.src.sum()>=15 and (1-g.src).sum()>=15 and g[v].std()>0})
        if len(a)<4: continue
        rows.append(dict(method=meth,variable=v,sites=len(a),median_within_site_AUC=a.median(),pct_sites_gt_half=(a>0.5).mean(),wilcoxon_p=wilcoxon(a-0.5).pvalue))
T=pd.DataFrame(rows); T.round(3).to_csv('weak_day_tower_within_site_auc_v71.csv',index=False)
pd.set_option('display.width',200); print(T.round(3).to_string(index=False))
# ---------- diel coupling: within-day CH4 vs LE ----------
P=H.dropna(subset=['ch4','LE']).copy()
P['nday']=P.groupby(['SITE_ID','day']).ch4.transform('size'); P=P[P.nday>=6]
P['ch4_a']=P.ch4-P.groupby(['SITE_ID','day']).ch4.transform('mean'); P['LE_a']=P.LE-P.groupby(['SITE_ID','day']).LE.transform('mean')
dc=P.groupby(['SITE_ID','method']).apply(lambda g:pd.Series(dict(rho_within_day=spearmanr(g.ch4_a,g.LE_a)[0],n=len(g),days=g.day.nunique()))).reset_index()
dc=dc.merge(cls[['SITE_ID','cls','flux']],on='SITE_ID'); dc.round(3).to_csv('weak_site_diel_CH4_LE_v71.csv',index=False)
print('\nwithin-day CH4 vs LE coupling by site class:'); print(dc.groupby(['method','cls']).rho_within_day.agg(['median','size']).round(3))
print('weak-source-site vs weak-sink-site AUC %.2f, MW p %.3f; rho with site flux %.2f p %.3f'%(roc_auc_score((dc.cls=='weak source').astype(int),dc.rho_within_day),
      mannwhitneyu(dc[dc.cls=='weak source'].rho_within_day,dc[dc.cls=='weak sink'].rho_within_day).pvalue,*spearmanr(dc.rho_within_day,dc.flux)))
# ---------- site level: mean LE and uptake ----------
S=D.groupby('SITE_ID')[['LE_day','uptake_daytime','resp_night']].mean().reset_index().merge(cls,on='SITE_ID')
for v in ['LE_day','uptake_daytime','resp_night']:
    d=S.dropna(subset=[v]); print(f'site-level {v}: weak-source vs weak-sink AUC %.2f (n=%d), rho with flux %.2f p %.3f'%(roc_auc_score((d.cls=='weak source').astype(int),d[v]),len(d),*spearmanr(d[v],d.flux)))
