import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
s=pd.read_excel('/mnt/user-data/uploads/SMUD/Studies_and_Fluxes_cleaned.xlsx',sheet_name='Sheet1')
q=s[['Q01','Q02','Q03','Q04']].notna().any(axis=1)
mp={'Forest':'Forest','Rainforest':'Forest','Woodland':'Forest','Grassland':'Grassland','Savanna':'Grassland',
    'Shrub':'Shrubland','Desert':'Shrubland','Tundra':'Shrubland'}
c=s[~q & s.Annual.notna() & s.Ecosystem.isin(mp) & s.Flux_method.astype(str).str.contains('chamber')].copy()
c['eco']=c.Ecosystem.map(mp); c['flux']=c.Annual   # treated as mg C m-2 d-1, as in 09_NEON_FLUXNETComparison.R
print('chamber rows',len(c),'outliers |f|>100:',(c.flux.abs()>100).sum()); c=c[c.flux.abs()<=100]
c['study']=c.Paper_author.astype(str)+' '+c.Paper_year.astype(str)
c[['study','Site_name','Ecosystem','eco','Latitude','Longitude','flux']].to_csv('smud_upland_chambers.csv',index=False)
m=pd.read_csv('/home/claude/memo/sites_memo.csv'); m=m[~m.SITE_ID.isin(['KONA','US-JRn'])]
rows=[]
for e in ['Forest','Grassland','Shrubland','All']:
    cc=c if e=='All' else c[c.eco==e]; mm=m if e=='All' else m[m.EcoType==e]
    u=mannwhitneyu(mm.flux,cc.flux)
    rows.append(dict(eco=e,n_chamber=len(cc),n_studies=cc.study.nunique(),chamber_med=cc.flux.median(),chamber_q25=cc.flux.quantile(.25),chamber_q75=cc.flux.quantile(.75),
      chamber_pct_uptake=(cc.flux<0).mean(),memo_med=mm.soil_sink_MeMo2.median(),n_sites=len(mm),tower_med=mm.flux.median(),tower_q25=mm.flux.quantile(.25),tower_q75=mm.flux.quantile(.75),
      tower_pct_sink=(mm.flux<=0).mean(),tower_pct_in_chamber_IQR=mm.flux.between(cc.flux.quantile(.25),cc.flux.quantile(.75)).mean(),
      tower_pct_above_chamber_q75=(mm.flux>cc.flux.quantile(.75)).mean(),mw_p=u.pvalue,auc=u.statistic/len(mm)/len(cc)))
r=pd.DataFrame(rows); r.to_csv('bench_summary.csv',index=False); print(r.round(3).T.to_string())
# chamber by class of tower? weak sinks vs chambers
w=m[m.cls=='weak sink']; print('weak-sink towers median',w.flux.median(),'chamber median',c.flux.median(), 'weak sink within chamber IQR',w.flux.between(c.flux.quantile(.25),c.flux.quantile(.75)).mean())
print('chamber pct in weak sink range (-1,0]',c.flux.between(-1,0,inclusive='right').mean(),'strong sink',(c.flux<=-1).mean(),'weak src',c.flux.between(0,5,inclusive='right').mean(),'strong src',(c.flux>5).mean())
print('towers same',[round(x,3) for x in [(m.flux<=-1).mean(),m.flux.between(-1,0,inclusive='right').mean(),m.flux.between(0,5,inclusive='right').mean(),(m.flux>5).mean()]])
print('memo range',m.soil_sink_MeMo2.min(),m.soil_sink_MeMo2.max())
