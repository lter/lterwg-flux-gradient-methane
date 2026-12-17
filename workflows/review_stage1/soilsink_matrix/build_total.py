# NOTE: the input table's delta_SMUD (flux minus SMUD) is dropped on load and not used. The MeMo departure is
# named departure_MeMo here; outputs written before 2026-12-16 called it delta_SMUD.
import pandas as pd,numpy as np
from scipy.stats import spearmanr,rankdata
t=pd.read_csv('/home/claude/modis/site_table_modis.csv')[['SITE_ID','method','EcoType','cls','flux','soil_sink_SMUD','delta_SMUD','delta_MeMo','GPP_gC','ET_mm','root_m','wtd_m']]
w=pd.read_csv('/home/claude/site/site_table_wetness.csv').drop(columns=['method','EcoType','cls','flux','wtd_m','root_m','pct_src_months'])
lai=pd.read_csv('/home/claude/lai/site_lai_summary.csv')[['SITE_ID','LAI_peak']]
eco=pd.read_csv('/home/claude/eco/site_ecostress.csv')[['SITE_ID','cool4K','n_scenes']]
lo=pd.read_csv('/home/claude/lai/leafoff_vs_leafon_by_site.csv'); lo['leafon_minus_leafoff']=lo.on_mean-lo.off_mean
t=t.drop(columns=['delta_SMUD','cls','flux']).merge(pd.read_csv('/home/claude/memo/sites_memo.csv')[['SITE_ID','delta_MeMo2','cls','flux']].rename(columns={'delta_MeMo2':'departure_MeMo'}),on='SITE_ID')
t=t[~t.SITE_ID.isin(['KONA','US-JRn'])]   # cropland and gas-well plume monitor excluded (18 Nov)
d=t.merge(w,on='SITE_ID',how='left').merge(lai,on='SITE_ID',how='left').merge(eco,on='SITE_ID',how='left').merge(lo[['SITE_ID','leafon_minus_leafoff']],on='SITE_ID',how='left')
d.loc[d.n_scenes<8,'cool4K']=np.nan
dn=pd.read_csv('/home/claude/site/site_diel_coupling.csv')[['SITE_ID','day_mean','night_mean']]
d=d.merge(dn,on='SITE_ID',how='left')
d['rel_day_excess']=(d.day_mean-d.night_mean)/(d.day_mean.abs()+d.night_mean.abs())
lo2=lo.assign(rel_leafon=(lo.on_mean-lo.off_mean)/(lo.on_mean.abs()+lo.off_mean.abs()))[['SITE_ID','rel_leafon']]
d=d.merge(lo2,on='SITE_ID',how='left')
d['shallow_wt']=-np.log10(d.wtd_m.clip(lower=0.1))
d['vertisol']=d.wrb.astype(str).str.contains('Vertisol').astype(float)
G={'Wet areas in or near footprint':[('herb_wetland_1000m','Wetland cover <1 km (WorldCover)'),('water_1000m','Open water <1 km (WorldCover)'),('Fw_max','Max inundated fraction (WAD2M)'),('cool4K','Cool wet patches (ECOSTRESS)'),('sat_rz','Root-zone saturation'),('frac_months_rz_above_fc','Months root zone > field capacity'),('shallow_wt','Shallow water table')],
   'Plant activity':[('LAI_peak','Peak LAI (MODIS)'),('GPP_gC','GPP (MODIS)'),('ET_mm','ET (MODIS)'),('root_m','Root depth')],
   'Transport signature in CH4 flux':[('rel_day_excess','Daytime CH4 excess (relative)'),('rho_VPD_within_day','Within-day CH4–VPD coupling'),('rel_leafon','Leaf-on CH4 excess (relative)')],
   'Soil properties':[('rz_clay','Root-zone clay'),('rz_bd','Root-zone bulk density'),('rz_afp','Root-zone air-filled porosity'),('rz_om','Root-zone organic matter'),('clay_contrast','Clay increase with depth'),('restrictive_layer','Restrictive subsoil layer'),('vertisol','Vertisol')]}
d.to_csv('matrix_site_data.csv',index=False)
IX={'IDX_Wet':'Wet areas in or near footprint','IDX_Plant':'Plant activity','IDX_Transport':'Transport signature in CH4 flux'}
for k,g in IX.items():
    P=pd.DataFrame({v:d[v].rank(pct=True) for v,_ in G[g]}); d[k]=P.mean(axis=1,skipna=True)
d.to_csv('matrix_site_data.csv',index=False)
subsets={'All sites':d,'Weak sites':d[d.cls.isin(['weak sink','weak source'])],'Strong-source sites':d[d.cls=='strong source'],'Gradient (GF)':d[d.method=='GF'],'Eddy cov. (EC)':d[d.method=='EC']}
rows=[]
for g,vs in G.items():
    for v,lab in vs:
        r=dict(group=g,var=v,label=lab)
        for s,x in subsets.items():
            m=x[[v,'departure_MeMo']].dropna()
            if m[v].nunique()>=2 and len(m)>=6: rho,p=spearmanr(m[v],m.departure_MeMo); r[s]=rho; r[s+'_p']=p; r[s+'_n']=len(m)
            else: r[s]=np.nan; r[s+'_p']=np.nan; r[s+'_n']=len(m)
        rows.append(r)
R=pd.DataFrame(rows); R.to_csv('matrix_rho.csv',index=False)
pd.set_option('display.width',250)
print(R[['group','label']+list(subsets)+[s+'_p' for s in subsets]].round(2).to_string())
for s,x in subsets.items():
    out=[]
    for g in IX:
        rho,p=spearmanr(x[g],x.departure_MeMo,nan_policy='omit'); out.append(f'{g} {rho:+.2f} (p {p:.3f})')
    # partials
    def pc(a,b,z):
        m=x[[a,b,z]].dropna(); ra,rb,rz=[rankdata(m[c]) for c in (a,b,z)]
        ea=ra-np.polyval(np.polyfit(rz,ra,1),rz); eb=rb-np.polyval(np.polyfit(rz,rb,1),rz); return spearmanr(ea,eb)
    a=pc('IDX_Wet','departure_MeMo','IDX_Plant'); b=pc('IDX_Plant','departure_MeMo','IDX_Wet'); c=pc('IDX_Transport','departure_MeMo','IDX_Wet')
    print(s,len(x),'|',' ; '.join(out),f'| partial wet|plant {a[0]:+.2f} p {a[1]:.3f}; plant|wet {b[0]:+.2f} p {b[1]:.3f}; transport|wet {c[0]:+.2f} p {c[1]:.3f}')
print(d.sort_values('departure_MeMo',ascending=False)[['SITE_ID','method','EcoType','cls','departure_MeMo','IDX_Wet','IDX_Plant','IDX_Transport','herb_wetland_1000m','water_1000m','rel_day_excess','rel_leafon']].head(22).round(2).to_string())
print('wet vs plant',spearmanr(d.IDX_Wet,d.IDX_Plant,nan_policy='omit')); print('wet vs transport',spearmanr(d.IDX_Wet,d.IDX_Transport,nan_policy='omit'))
