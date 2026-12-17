import warnings; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np
from scipy.stats import spearmanr
rng=np.random.default_rng(11)
# ---- towers
A=pd.read_pickle('/home/claude/nd/alldays.pkl')
clim=A.groupby('SITE_ID').agg(MAT=('Tair','mean'),Pday=('precip','mean')).reset_index(); clim['MAP']=clim.Pday*365.25
S=pd.read_csv('/home/claude/site/site_table_wetness.csv')[['SITE_ID','method','EcoType','cls','flux','root_m','wtd_m','pct_src_months']].merge(clim[['SITE_ID','MAT','MAP']],on='SITE_ID',how='left')
S=S.merge(pd.read_csv('/home/claude/site/site_classes.csv')[['SITE_ID','lat','lon']],on='SITE_ID')
S['tundra']=S.SITE_ID.isin(['US-A03','RU-Cok','US-NGC','CA-HPC','CA-TVC','CA-Mtk','CA-RSB','US-ICh','US-ICt','US-BZS','US-EML','HEAL','BARR','TOOL','US-Uaf'])&(S.MAT<0)
# ---- SMUD chambers (uplands)
x=pd.read_excel('/mnt/user-data/uploads/SMUD/Studies_and_Fluxes_cleaned.xlsx')
mon=['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec']
x['flux_CH4']=x.Annual.where(x.Annual.notna(),x[mon].mean(axis=1)); x['flux_CH4']=x.flux_CH4.where(x.flux_CH4.notna(),x[['Spring','Summer','Autumn','Winter']].mean(axis=1))
x=x[x.Ecosystem.isin(['Forest','Rainforest','Woodland','Grassland','Savanna','Tundra','Shrub','Desert'])&x.flux_CH4.between(-20,20)&x['MAT_2 (ERA5)'].notna()&x['MAP_2 (ERA5)'].notna()].copy()
x['flux_C']=x.flux_CH4*12/16   # mg C m-2 d-1
grp={'Forest':'Forest','Rainforest':'Forest','Woodland':'Forest','Grassland':'Grassland','Savanna':'Grassland','Shrub':'Shrubland','Desert':'Shrubland','Tundra':'Tundra'}
x['grp']=x.Ecosystem.map(grp); x['MAT']=x['MAT_2 (ERA5)']; x['lMAP']=np.log10(x['MAP_2 (ERA5)'].clip(lower=10))
print('SMUD upland records',len(x),x.grp.value_counts().to_dict(),'median mg C/d',round(x.flux_C.median(),3))
S['lMAP']=np.log10(S.MAP.clip(lower=10))
sd=x[['MAT','lMAP']].std().values
def ref(r,k=10):
    pool=x[x.grp==('Tundra' if r.tundra else r.EcoType)]
    if len(pool)<k: pool=x[x.grp.isin([r.EcoType,'Tundra'])]
    d=np.sqrt(((pool[['MAT','lMAP']].values-[r.MAT,r.lMAP])/sd)**2).sum(1)
    nn=pool.iloc[np.argsort(d)[:k]]
    return pd.Series(dict(soil_sink_SMUD=nn.flux_C.median(),soil_sink_SMUD_q25=nn.flux_C.quantile(.25),soil_sink_SMUD_q75=nn.flux_C.quantile(.75),SMUD_climate_dist=np.sort(d)[:k].mean()))
S=pd.concat([S,S.apply(ref,axis=1)],axis=1)
# MeMo by ecosystem class (coarse mapping)
memo=pd.read_csv('/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/METHANE/OUTPUT/process_model_upland_CH4_uptake_values.csv').set_index('ecosystem_class').daily_mgC_m2_day
def mc(r):
    if r.tundra: return 'Tundra'
    if r.EcoType=='Forest': return 'Boreal evergreen forest' if r.MAT<2 else ('Tropical evergreen forest' if r.MAT>20 else 'Temperate deciduous forest')
    if r.EcoType=='Grassland': return 'Grassland/steppe'
    return 'Open shrubland'
S['memo_class']=S.apply(mc,axis=1); S['soil_sink_MeMo']=S.memo_class.map(memo)
S['delta_SMUD']=S.flux-S.soil_sink_SMUD; S['delta_MeMo']=S.flux-S.soil_sink_MeMo
S.to_csv('tower_vs_soilsink.csv',index=False)
# ---- summaries: by ecosystem type and site class, bootstrap over sites
def boot(v,n=2000):
    v=np.asarray(v); b=[np.mean(rng.choice(v,len(v))) for _ in range(n)]; return np.mean(v),np.percentile(b,2.5),np.percentile(b,97.5)
rows=[]
for keyname,keys in [('all',[None]),('EcoType',S.EcoType.unique()),('cls',S.cls.unique()),('method',S.method.unique())]:
    for k in keys:
        d=S if k is None else S[S[keyname]==k]
        for col in ['flux','soil_sink_SMUD','soil_sink_MeMo','delta_SMUD','delta_MeMo']:
            m,lo,hi=boot(d[col].dropna()); rows.append(dict(group=keyname,level=k or 'all',variable=col,n=d[col].notna().sum(),mean=m,lo95=lo,hi95=hi,median=d[col].median()))
B=pd.DataFrame(rows); B.round(3).to_csv('soilsink_correction_summary.csv',index=False)
pd.set_option('display.width',220)
print(B[B.variable.isin(['flux','soil_sink_SMUD','delta_SMUD','delta_MeMo'])].round(2).to_string(index=False))
# ---- weak sites only (the paper's focus)
w=S[S.cls.isin(['weak sink','weak source'])]
for col in ['flux','soil_sink_SMUD','delta_SMUD','delta_MeMo']:
    m,lo,hi=boot(w[col].dropna()); print(f'weak sites {col}: mean {m:.2f} [{lo:.2f}, {hi:.2f}] median {w[col].median():.2f}')
print('fraction of sites where tower flux > soil-sink reference (SMUD):',round((S.delta_SMUD>0).mean(),2),' weak sites:',round((w.delta_SMUD>0).mean(),2))
print('rank corr tower flux vs SMUD reference: rho %.2f p %.3f'%spearmanr(S.flux,S.soil_sink_SMUD,nan_policy='omit'))
