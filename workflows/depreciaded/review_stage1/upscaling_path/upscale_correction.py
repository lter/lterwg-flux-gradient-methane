import warnings; warnings.filterwarnings('ignore')
import pandas as pd,numpy as np,rasterio
rng=np.random.default_rng(5)
S=pd.read_csv('tower_vs_soilsink.csv')
S['grp']=np.where(S.tundra,'Tundra',S.EcoType)
g=pd.read_csv('/home/claude/gw/domain_sample_lc.csv')
LC={10:'Forest',20:'Shrubland',30:'Grassland',100:'Tundra'}
g['grp']=g.lc.map(LC)
# total sampled land area (km2): WorldClim 10' cells, lat -56..75, MAP>=100
with rasterio.open('/home/claude/wc/wc2.1_10m_bio_12.tif') as r: mp=r.read(1).astype(float); mp[mp==r.nodata]=np.nan; T=r.transform
lat=np.array([T.f+T.e*(i+0.5) for i in range(mp.shape[0])])
cell=(1/6*111.32)**2*np.cos(np.radians(lat))[:,None]*np.ones_like(mp)
ok=np.isfinite(mp)&(mp>=100)&((lat>-56)&(lat<75))[:,None]
A_total=cell[ok].sum()
g=g[g.lc.notna()]
print('total sampled land %.1f Mkm2; sample points with land cover %d'%(A_total/1e6,len(g)))
share=g.groupby(['grp','inside'],dropna=False).size()/len(g)
area=(share*A_total).rename('area_km2').reset_index(); area=area[area.grp.notna()]
print(area.assign(Mkm2=area.area_km2/1e6).round(2).to_string(index=False))
def boot(v,n=4000): v=np.asarray(v); return np.array([rng.choice(v,len(v)).mean() for _ in range(n)])
res=[]
for lab,sub in [('all sites',S),('excluding wetland-dominated footprints (RU-Cok, US-A03)',S[~S.SITE_ID.isin(['RU-Cok','US-A03'])]),('weak sites only',S[S.cls.isin(['weak sink','weak source'])])]:
    tot_in=np.zeros(4000); tot_out=np.zeros(4000); sink_in=0
    for grp in ['Forest','Shrubland','Grassland','Tundra']:
        d=sub[sub.grp==grp].dropna(subset=['delta_SMUD'])
        if len(d)<3: d=sub[sub.grp.isin([grp,'Shrubland','Grassland'])].dropna(subset=['delta_SMUD']) if grp=='Tundra' else d
        b=boot(d.delta_SMUD)*365/1000          # g C m-2 yr-1
        a_in=area[(area.grp==grp)&(area.inside==True)].area_km2.sum()*1e6; a_out=area[(area.grp==grp)&(area.inside==False)].area_km2.sum()*1e6
        tot_in+=b*a_in/1e12; tot_out+=b*a_out/1e12      # Tg C yr-1
        sink_in+=d.soil_sink_SMUD.mean()*365/1000*a_in/1e12
        res.append(dict(set=lab,group=grp,n_sites=len(d),delta_gC_m2_yr=b.mean(),lo=np.percentile(b,2.5),hi=np.percentile(b,97.5),area_inside_Mkm2=a_in/1e12,area_outside_Mkm2=a_out/1e12))
    c=16/12
    res.append(dict(set=lab,group='TOTAL inside domain (Tg CH4/yr)',delta_gC_m2_yr=np.nan,tot=tot_in.mean()*c,lo=np.percentile(tot_in,2.5)*c,hi=np.percentile(tot_in,97.5)*c,soil_sink_inside_TgCH4=sink_in*c))
    res.append(dict(set=lab,group='TOTAL outside domain, unconstrained (Tg CH4/yr)',tot=tot_out.mean()*c,lo=np.percentile(tot_out,2.5)*c,hi=np.percentile(tot_out,97.5)*c))
R=pd.DataFrame(res); pd.set_option('display.width',250); print(R.round(2).to_string(index=False)); R.round(3).to_csv('upscaled_soilsink_correction.csv',index=False)
