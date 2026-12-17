import numpy as np,pandas as pd
exec(open('upscale.py').read().split("rows=[]")[0])
F=pd.read_csv('global_points_terms_wad2m.csv')[['Fw_mean']].values[:,0]; g['Fw_mean']=F
g['wet_land_raw']=g.wet_land; g['wet_land']=np.maximum(0,g.wet_land_raw-g.Fw_mean)
W,V=terms(p0); g['W'],g['V']=W,V; g['upland_frac']=1-g.Fw_mean
g.to_csv('global_points_terms_wad2m_adj.csv',index=False)
R=pd.read_csv('global_terms_wad2m.csv'); R=R[R.variant=='Fw_mean|excess'].rename(columns={'hotspots':'wetland_Tg','hot_lo':'wetland_lo','hot_hi':'wetland_hi','veg':'veg_Tg'})
R.to_csv('global_terms_wad2m_adj.csv',index=False)
w=W*g.upland_frac; hi=g.wet_land>0.2
print('share of hot-spot Tg from points with >20%% wet cover beyond WAD2M: %.2f; area share %.3f'%(w[hi].sum()/w.sum(),(hi*g.upland_frac).sum()/g.upland_frac.sum()))
print('points with any hot spot left: %.3f (before %.3f)'%((g.wet_land>0).mean(),(g.wet_land_raw>0).mean()))
