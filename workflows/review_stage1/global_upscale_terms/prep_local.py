import rasterio,numpy as np,pandas as pd
g=pd.read_csv('/home/claude/gw/domain_sample_lc.csv'); g=g[g.lc.isin([10,20,30,100])].reset_index(drop=True)
Tm=[]
for m in range(1,13):
    with rasterio.open(f'/home/claude/wc/wc2.1_10m_tavg_{m:02d}.tif') as r:
        v=np.array([x[0] for x in r.sample(zip(g.lon,g.lat))],float); v[v==r.nodata]=np.nan; Tm.append(v)
Tm=np.array(Tm).T; g['frac_frozen']=np.nanmean(Tm<0,axis=1)
for m in range(12): g[f'T{m+1}']=Tm[:,m]
g['root_m']=10**g.lroot; g['wtd_m']=10**g.lWTD
g['reach']=(g.root_m/g.wtd_m.clip(lower=0.05)).clip(0,1)
# SMUD analog soil sink (same method as towers)
x=pd.read_excel('/mnt/user-data/uploads/SMUD/Studies_and_Fluxes_cleaned.xlsx')
mon=['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec']
x['flux_CH4']=x.Annual.where(x.Annual.notna(),x[mon].mean(axis=1)); x['flux_CH4']=x.flux_CH4.where(x.flux_CH4.notna(),x[['Spring','Summer','Autumn','Winter']].mean(axis=1))
x=x[x.Ecosystem.isin(['Forest','Rainforest','Woodland','Grassland','Savanna','Tundra','Shrub','Desert'])&x.flux_CH4.between(-20,20)&x['MAT_2 (ERA5)'].notna()&x['MAP_2 (ERA5)'].notna()].copy()
x['flux_C']=x.flux_CH4*12/16
grp={'Forest':'Forest','Rainforest':'Forest','Woodland':'Forest','Grassland':'Grassland','Savanna':'Grassland','Shrub':'Shrubland','Desert':'Shrubland','Tundra':'Tundra'}
x['grp']=x.Ecosystem.map(grp); x['MAT']=x['MAT_2 (ERA5)']; x['lMAP']=np.log10(x['MAP_2 (ERA5)'].clip(lower=10))
sd=x[['MAT','lMAP']].std().values
LC={10:'Forest',20:'Shrubland',30:'Grassland',100:'Tundra'}; g['grp']=g.lc.map(LC)
P={k:(v[['MAT','lMAP']].values,v.flux_C.values) for k,v in x.groupby('grp')}
def ref(gp,mat,lmap,k=10):
    X,f=P[gp]; d=np.sqrt((((X-[mat,lmap])/sd)**2).sum(1)); return np.median(f[np.argsort(d)[:k]])
g['soil_sink']=[ref(a,b,c) for a,b,c in zip(g.grp,g.MAT,g.lMAP)]
print(g.groupby('grp')[['soil_sink','reach','frac_frozen']].describe().T.round(3))
g.to_csv('glob_local.csv',index=False)
