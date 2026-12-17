import pandas as pd,numpy as np
from scipy.stats import kruskal,spearmanr
WRB=['Acrisols','Albeluvisols','Alisols','Andosols','Arenosols','Calcisols','Cambisols','Chernozems','Cryosols','Durisols','Ferralsols','Fluvisols','Gleysols','Gypsisols','Histosols','Kastanozems','Leptosols','Lixisols','Luvisols','Nitisols','Phaeozems','Planosols','Plinthosols','Podzols','Regosols','Solonchaks','Solonetz','Stagnosols','Umbrisols','Vertisols']
c=pd.read_csv('site_classes.csv'); soil=pd.read_csv('site_soilgrids.csv'); lc=pd.read_csv('site_worldcover.csv'); di=pd.read_csv('site_diel_coupling.csv')
g=pd.concat([pd.read_csv('/home/claude/gw/site_gw_root.csv').rename(columns={'Site':'SITE_ID','root_depth_m':'root_mm'})[['SITE_ID','wtd_m','root_mm']],pd.read_csv('/home/claude/gw/ec_site_wtd_root.csv')[['SITE_ID','wtd_m','root_mm']]])
g['root_m']=g.root_mm/1000; g['root_reaches_wt']=g.root_m>=g.wtd_m; g['wt_minus_root_m']=g.wtd_m-g.root_m
soil['wrb']=soil.wrb_code.map(lambda k: WRB[int(k)] if pd.notna(k) and int(k)<len(WRB) else np.nan)
soil['hydromorphic_soil']=soil.wrb.isin(['Gleysols','Histosols','Stagnosols','Planosols','Fluvisols','Cryosols'])
# documented land use / footprint notes from site descriptions (see sources in report); blank = not documented in what was checked
doc={'US-ABa':'grazed (cattle); seasonally flooded pasture','US-ABb':'ungrazed plot on cattle ranch; seasonally flooded pasture','US-ABc':'grazed (cattle) improved pasture','US-ABd':'ungrazed plot on cattle ranch',
 'US-PAS':'pasture; periodic flooding','US-ONA':'flatwoods; periodic flooding','SJER':'cattle herd (low density); pasture surroundings','CLBJ':'cattle grazing; fossil fuel extraction',
 'LAJA':'periodically grazed; dairy cattle at station','CPER':'cattle grazing','JORN':'cattle grazing history','NOGP':'cattle-grazed rangeland',
 'TEAK':'USFS grazing allotment','SOAP':'logging, grazing','SCBI':'former beef cattle station; pasture/hay in landscape','US-JRn':'mowed meadow; hydraulic fracturing (CH4 source) nearby',
 'DELA':'seasonally flooded bottomland','LENO':'bottomland, seasonal flooding; wetlands in site','US-PFa':'wetlands in footprint (tall tower)','RU-Fy2':'paludified spruce forest and bog in same landscape',
 'BLAN':'hay fields, tree nursery','MLBS':'natural lake on site; Fluvaquent soils'}
d=c.merge(g,on='SITE_ID',how='left').merge(soil,on='SITE_ID',how='left').merge(lc,on='SITE_ID',how='left').merge(di.drop(columns='method'),on='SITE_ID',how='left')
d['documented']=d.SITE_ID.map(doc).fillna('')
d['livestock']=d.documented.str.contains('cattle|grazed|grazing|pasture',case=False)
d['flooding_or_wetland']=d.documented.str.contains('flood|wetland|bog|paludified|lake',case=False)|(d.herb_wetland_500m>0.02)|(d.water_500m>0.02)
d['fossil_fuel']=d.documented.str.contains('fossil|fractur',case=False)
d['daytime_coupled']=(d.day_minus_night>0)&(d.rho_VPD_within_day>0.1)
d.to_csv('site_attribute_table.csv',index=False)
order=['strong sink','weak sink','weak source','strong source']
num=['wtd_m','root_m','wt_minus_root_m','clay_0-5cm','sand_0-5cm','soc_0-5cm','bdod_0-5cm','phh2o_0-5cm','cec_0-5cm','clay_60-100cm','soc_60-100cm',
     'tree_1000m','grass_1000m','crop_1000m','built_1000m','water_1000m','herb_wetland_1000m','water_250m','herb_wetland_250m',
     'day_minus_night','rho_VPD_within_day','rho_Tsoil','rho_SW','spikiness']
rows=[]
for v in num:
    grp=[d.loc[d.cls==k,v].dropna() for k in order]; H,p=kruskal(*grp) if all(len(x)>1 for x in grp) else (np.nan,np.nan)
    rho=spearmanr(d[v],d.flux,nan_policy='omit')[0]
    rows.append(dict(variable=v,**{k:np.median(x) for k,x in zip(order,grp)},KW_p=p,rho_with_flux=rho))
T=pd.DataFrame(rows); print(T.round(3).to_string(index=False)); T.round(4).to_csv('class_comparison_numeric.csv',index=False)
for b in ['livestock','flooding_or_wetland','fossil_fuel','hydromorphic_soil','root_reaches_wt','daytime_coupled']:
    print(b, d.groupby('cls',observed=True)[b].agg(['sum','size']).reindex(order).apply(lambda r:f"{int(r['sum'])}/{int(r['size'])}",axis=1).to_dict())
print(d.groupby('cls',observed=True).wrb.agg(lambda x:x.value_counts().head(4).to_dict()).reindex(order))
