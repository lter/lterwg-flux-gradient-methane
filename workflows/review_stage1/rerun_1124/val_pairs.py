import pandas as pd,numpy as np
from scipy import stats
H={'SE-Sto':{1:.43,2:1.0,3:1.63,4:2.0,5:3.0},'SE-Svb':{8:35,13:85,16:150},'US-Uaf':{1:1,2:2,3:4,4:8}}
ZEC={'SE-Sto':2.21,'SE-Svb':85,'US-Uaf':8}; COL={'SE-Sto':3,'SE-Svb':150,'US-Uaf':8}
K=12.011*86400/1e6  # nmol m-2 s-1 -> mg C m-2 d-1
v=pd.read_csv('/home/claude/modis/val_ch4_9min.csv.gz'); v=v[(v.cross_grad_flag!=1)&v.FG_mean.notna()&v.EC_mean.notna()]
v.loc[v.site=='SE-Sto',['FG_mean','EC_mean']]*=1000   # umol -> nmol
lim=v.groupby('site').FG_mean.transform(lambda x:x.abs().quantile(.99)); v=v[v.FG_mean.abs()<=lim]
t=pd.to_datetime(v['timeEndA.local'],format='mixed'); v['ym']=t.dt.to_period('M')
v['zA']=[H[s].get(a) for s,a in zip(v.site,v.TowerPosition_A)]; v['zB']=[H[s].get(b) for s,b in zip(v.site,v.TowerPosition_B)]
v=v.dropna(subset=['zA','zB']); v['zGF']=np.sqrt(v.zA*v.zB); v['pair']=v.TowerPosition_A.astype(int).astype(str)+'_'+v.TowerPosition_B.astype(int).astype(str)
S=[]
for s in ZEC:
    d=pd.read_csv(f'/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/Validation_Sites/Storage_Flux/SinglePoint/{s}_storage_flux_1pt.csv')
    d['ym']=pd.to_datetime(d['time.rounded'],format='mixed').dt.to_period('M'); S.append(d.groupby('ym').storage_flux_1pt.mean().rename('S1').reset_index().assign(site=s))
S=pd.concat(S)
mo=v.groupby(['site','pair','ym']).agg(GF=('FG_mean','mean'),EC=('EC_mean','mean'),n=('FG_mean','size'),zGF=('zGF','first')).reset_index()
mo=mo[mo.n>=30].merge(S,on=['site','ym'],how='left'); mo['S1']=mo.S1.fillna(0)
mo['GF_tot']=(mo.GF+mo.S1*mo.zGF/mo.site.map(COL))*K; mo['EC_tot']=(mo.EC+mo.S1*mo.site.map(ZEC)/mo.site.map(COL))*K
mo['GF_turb']=mo.GF*K; mo['EC_turb']=mo.EC*K
mo.to_csv('pair_monthly.csv',index=False)
rows=[]
for (s,p),g in mo.groupby(['site','pair']):
    if len(g)<3: continue
    rows.append(dict(site=s,pair=p,zGF=round(g.zGF.iloc[0],2),months=len(g),GF=g.GF_tot.mean(),EC=g.EC_tot.mean(),ratio=g.GF_tot.sum()/g.EC_tot.sum(),
      r=stats.pearsonr(g.GF_tot,g.EC_tot)[0],src_GF=(g.GF_tot>0).mean(),src_EC=(g.EC_tot>0).mean(),sign_agree=(np.sign(g.GF_tot)==np.sign(g.EC_tot)).mean(),
      ratio_turb=g.GF_turb.sum()/g.EC_turb.sum()))
R=pd.DataFrame(rows); pd.set_option('display.width',200); print(R.round(2).to_string(index=False)); R.round(3).to_csv('pair_summary.csv',index=False)
print('\nstorage effect on monthly ratio: median |ratio-ratio_turb| %.3f'%(R.ratio-R.ratio_turb).abs().median())
print('log-ratio spread by site:'); print(R.assign(lr=np.log(R.ratio.where(R.ratio>0))).groupby('site').lr.agg(['median','std']).round(2))
