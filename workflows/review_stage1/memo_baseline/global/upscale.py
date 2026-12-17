import pandas as pd,numpy as np,rasterio
g=pd.read_csv('/home/claude/glob_memo/glob_local.csv')
wc=pd.read_csv('/home/claude/glob/glob_worldcover1km.csv',index_col=0); g=g.join(wc)
L=pd.read_csv('/home/claude/glob/glob_lai_monthly.csv').pivot(index='i',columns='month',values='LAI')
L=L.reindex(g.index); pk=L.max(axis=1); Lrel=L.div(pk.replace(0,np.nan),axis=0).fillna(0)
g['LAI_peak']=pk; g['LAIrel_mean']=Lrel.mean(axis=1)
ok=g.wet_land.notna()&L.notna().sum(axis=1).ge(10)
print('points',len(g),'usable',ok.sum(),'| wet_land>0:',(g.wet_land>0).mean().round(3),'mean wet_land',g.wet_land.mean().round(4))
# area per sample point
d0=pd.read_csv('/home/claude/gw/domain_sample_lc.csv')
with rasterio.open('/home/claude/wc/wc2.1_10m_bio_12.tif') as r: mp=r.read(1).astype(float); mp[mp==r.nodata]=np.nan; T=r.transform
lat=np.array([T.f+T.e*(i+0.5) for i in range(mp.shape[0])]); cell=(1/6*111.32)**2*np.cos(np.radians(lat))[:,None]*np.ones_like(mp)
A_total=cell[np.isfinite(mp)&(mp>=100)&((lat>-56)&(lat<75))[:,None]].sum()*1e6   # m2
a_pt=A_total/d0.lc.notna().sum()
g=g[ok].copy(); scale=a_pt*len(g[g.index.isin(g.index)])/ok.sum()  # usable points stand in for all upland points
a_pt_eff=a_pt*(len(ok)/ok.sum())
print('total land %.1f Mkm2; upland area %.1f Mkm2'%(A_total/1e12,len(ok)*a_pt/1e12))
Tm=g[[f'T{m}' for m in range(1,13)]].values; LR=Lrel.loc[g.index].values
def terms(p):
    a,c1,c2,q=p; f=np.where(Tm<0,0.1,q**((Tm-15)/10))
    W=(a*g.wet_land.values[:,None]*f).mean(1)
    V=((c1*g.reach.values[:,None]+c2*g.wet_land.values[:,None])*LR*f).mean(1)
    return W,V
conv=365*a_pt_eff*1e-15*16/12     # mg C m-2 d-1 at one point -> Tg CH4 yr-1
p0=np.load('/home/claude/enh_memo/full_params.npy'); B=np.load('/home/claude/enh_memo/boot_params.npy')
g['S']=g.soil_sink; g['W'],g['V']=terms(p0)
def tot(mask): return dict(soil_sink=g.S[mask].sum()*conv,wetland=g.W[mask].sum()*conv,veg=g.V[mask].sum()*conv)
band=pd.cut(g.lat,[-56,-23.5,23.5,50,75],labels=['Southern extratropics','Tropics','Northern temperate','Northern boreal/Arctic'])
subsets=[('All uplands',g.index==g.index),('Inside site domain',g.inside.values),('Outside site domain',~g.inside.values)]+[(f'{k} (land cover)',(g.grp==k).values) for k in ['Forest','Grassland','Shrubland','Tundra']]+[(str(b),(band==b).values) for b in band.cat.categories]
bootW=[];bootV=[]
for p in B:
    W,V=terms(p); bootW.append(W); bootV.append(V)
bootW=np.array(bootW); bootV=np.array(bootV)
cls_list=g.memo_class.unique(); rngS=np.random.default_rng(9); Sdraw=np.array([g.S.values+g.memo_class.map(dict(zip(cls_list,rngS.normal(0,1,len(cls_list))))).values*g.memo_sd.values for _ in range(200)])
rows=[]
for lab,mk in subsets:
    t=tot(mk); bw=bootW[:,mk].sum(1)*conv; bv=bootV[:,mk].sum(1)*conv
    bs=Sdraw[:,mk].sum(1)*conv; rows.append(dict(subset=lab,area_Mkm2=mk.sum()*a_pt_eff/1e12,soil_sink_Tg=t['soil_sink'],soil_lo=np.percentile(bs,2.5),soil_hi=np.percentile(bs,97.5),wetland_Tg=t['wetland'],wetland_lo=np.percentile(bw,2.5),wetland_hi=np.percentile(bw,97.5),
        veg_Tg=t['veg'],veg_lo=np.percentile(bv,2.5),veg_hi=np.percentile(bv,97.5),net_Tg=t['soil_sink']+t['wetland']+t['veg']))
R=pd.DataFrame(rows); pd.set_option('display.width',250); print(R.round(1).to_string(index=False)); R.to_csv('global_terms.csv',index=False)
# residual site offset (unexplained) scenario
s=pd.read_csv('/home/claude/enh_memo/site_resid.csv'); wk=s[s.cls.isin(['weak sink','weak source'])].resid
rng=np.random.default_rng(1); bm=[rng.choice(wk.values,len(wk)).mean() for _ in range(4000)]
for lab,mk in subsets[:2]:
    A=mk.sum()*a_pt_eff; f=lambda v: v*365*A*1e-15*16/12
    print(f'unexplained weak-site offset if applied to {lab}: {f(wk.mean()):.1f} Tg CH4/yr ({f(np.percentile(bm,2.5)):.1f} to {f(np.percentile(bm,97.5)):.1f}); mean resid {wk.mean():.2f} mg C')
# what drives V globally vs at sites
print('reach mean sites vs global:', round(pd.read_pickle('/home/claude/enh_memo/monthly.pkl').groupby('SITE_ID').reach.first().mean(),3), round(g.reach.mean(),3))
print('LAIrel_mean global',g.LAIrel_mean.mean().round(3),'| share of V from points with reach>0.5:',round(g.V[g.reach>0.5].sum()/g.V.sum(),2),'| share of uplands with reach>0.5:',round((g.reach>0.5).mean(),2))
print('share of W from points with wet_land>0.2:',round(g.W[g.wet_land>0.2].sum()/g.W.sum(),2),'area share',round((g.wet_land>0.2).mean(),3))
print('site wet_land range', pd.read_pickle('/home/claude/enh_memo/monthly.pkl').groupby('SITE_ID').wet_land.first().describe().round(3).to_dict())
g.to_csv('global_points_terms.csv',index=False)
