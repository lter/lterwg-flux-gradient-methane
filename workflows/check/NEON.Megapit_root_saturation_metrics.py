import pandas as pd, numpy as np, glob, re
h=pd.concat([pd.read_csv(f) for f in glob.glob('neon/mega/DP1.00096.001_*_mgp_perhorizon')])
mp=pd.concat([pd.read_csv(f) for f in glob.glob('neon/mega/DP1.00096.001_*_mgp_permegapit')])
di=pd.concat([pd.read_csv(f) for f in glob.glob('neon/mega/DP1.10066.001_*_mpr_perdepthincrement')])
rs=pd.concat([pd.read_csv(f) for f in glob.glob('neon/mega/DP1.10066.001_*_mpr_perrootsample')])
# horizon suffix: lowercase letters after master horizon letters; g = gleyed, f = frozen (permafrost)
def suf(n):
    n=str(n); m=re.sub(r"^[0-9]*",'',n); m=re.sub(r"'",'',m)
    return ''.join(ch for ch in m if ch.islower())
h['suf']=h.horizonName.map(suf)
h['gley']=h.suf.str.contains('g'); h['frozen']=h.suf.str.contains('f')
g=h.groupby('siteID').apply(lambda x: pd.Series({
    'gley_top_cm': x.loc[x.gley,'horizonTopDepth'].min() if x.gley.any() else np.nan,
    'frozen_top_cm': x.loc[x.frozen,'horizonTopDepth'].min() if x.frozen.any() else np.nan,
    'profile_bottom_cm': x.horizonBottomDepth.max(),
    'horizons': ' '.join(x.sort_values('horizonTopDepth').horizonName.astype(str))}),include_groups=False).reset_index()
mp1=mp.groupby('siteID').first()[['soilSuborder','soilGreatGroup','pitDepth']].reset_index()
mp1['aquic']=mp1.soilSuborder.astype(str).str.contains('Aqu|aqu')|mp1.soilGreatGroup.astype(str).str.contains('aqu|Aqu')
# roots: live roots per depth increment, average across profiles
rs=rs[rs.rootStatus=='live']
rb=rs.groupby('depthIncrementID').incrementRootBiomass.sum().reset_index()
rb=rb.merge(di[['depthIncrementID','topDepth','bottomDepth']].drop_duplicates('depthIncrementID'),on='depthIncrementID')
rb['siteID']=rb.depthIncrementID.str.split('.').str[0]; rb['prof']=rb.depthIncrementID.str.split('.').str[1]
def d95(x):
    p=x.groupby(['topDepth','bottomDepth']).incrementRootBiomass.mean().reset_index().sort_values('bottomDepth')
    c=p.incrementRootBiomass.cumsum()/p.incrementRootBiomass.sum()
    return pd.Series({'root_D50_cm':p.bottomDepth[c>=0.5].iloc[0],'root_D95_cm':p.bottomDepth[c>=0.95].iloc[0],
                      'root_max_cm':p.bottomDepth[p.incrementRootBiomass>0].max()})
r=rb.groupby('siteID').apply(d95,include_groups=False).reset_index()
out=g.merge(mp1,on='siteID',how='outer').merge(r,on='siteID',how='outer')
out['sat_top_cm']=out[['gley_top_cm','frozen_top_cm']].min(axis=1)
out['sat_minus_D95_cm']=out.sat_top_cm-out.root_D95_cm
out.rename(columns={'siteID':'SITE_ID'}).to_csv('megapit_site_metrics.csv',index=False)
pd.set_option('display.width',250)
print(out[['siteID','soilSuborder','aquic','gley_top_cm','frozen_top_cm','root_D50_cm','root_D95_cm','root_max_cm','sat_minus_D95_cm','pitDepth']].to_string(index=False))
