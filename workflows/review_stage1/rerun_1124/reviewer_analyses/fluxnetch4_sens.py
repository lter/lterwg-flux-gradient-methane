import numpy as np,pandas as pd,os,warnings; warnings.filterwarnings('ignore')
os.chdir('/home/claude/glob_memo')
exec(open('upscale.py').read().split("rows=[]")[0])
F=pd.read_csv('global_points_terms_wad2m.csv')[['Fw_mean']].values[:,0]; uf=1-F
g['wet_land']=np.maximum(0,g.wet_land.values-F)
S=(g.S.values*uf).sum()*conv
def tot(p): W,V=terms(p); return (W*uf).sum()*conv,(V*uf).sum()*conv
exec(open('/home/claude/enh_memo/fit_boot.py').read().split("p0=fit(m)")[0])
s=pd.read_csv('/home/claude/ec/ec_sites.csv').set_index('SITE_ID')
FX=['AT-Neu','CH-Cha','CH-Dav','FI-Hyy','RU-Cok','RU-Fy2']; FXF=['CH-Dav','FI-Hyy','RU-Fy2']
eco=m.groupby('SITE_ID').EcoType.first() if 'EcoType' in m else None
ecf=[x for x in m.SITE_ID.unique() if x in s.index and s.EcoType[x]=='Forest']
V={'All 71 sites':[],'Without FLUXNET-CH4 towers (6)':FX,'Without FLUXNET-CH4 forests (CH-Dav, FI-Hyy, RU-Fy2)':FXF,
   'Without all EC forest towers (%d)'%len(ecf):ecf,'Without each FLUXNET-CH4 forest, one at a time (range)':None}
rows=[]
for k,drop in V.items():
    if drop is None:
        nets=[]
        for x in FXF:
            p=fit(m[m.SITE_ID!=x]); w,v=tot(p); nets.append(S+w+v)
        rows.append(dict(variant=k,sites=m.SITE_ID.nunique()-1,net=f'{min(nets):.1f}–{max(nets):.1f}')); continue
    d=m[~m.SITE_ID.isin(drop)]; p=fit(d); w,v=tot(p)
    rows.append(dict(variant=k,sites=d.SITE_ID.nunique(),a_wetland=p[0],c_root=p[1],c_wetplant=p[2],q10=p[3],hot=w,veg=v,net=round(S+w+v,1)))
R=pd.DataFrame(rows); pd.set_option('display.width',250); print(R.round(2).to_string(index=False)); print('soil',round(S,1))
print('EC forests:',ecf)
R.to_csv('/home/claude/fxsens/fluxnetch4_forest_sensitivity.csv',index=False)
