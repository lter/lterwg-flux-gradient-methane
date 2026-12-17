import numpy as np,pandas as pd,os,warnings; warnings.filterwarnings('ignore')
os.chdir('/home/claude/glob_memo')
exec(open('upscale.py').read().split("rows=[]")[0])           # g, terms, conv, B, p0, Sdraw
F=pd.read_csv('global_points_terms_wad2m.csv')[['Fw_mean']].values[:,0]; uf=1-F
g['wet_land']=np.maximum(0,g.wet_land.values-F)
inside=g.inside.values; trop=(g.lat.abs()<23.5).values
S=(g.S.values*uf).sum()*conv; Sb=(Sdraw*uf).sum(1)*conv
def tot(p,mask=None):
    W,V=terms(p); mk=np.ones(len(g),bool) if mask is None else mask
    return (W*uf)[mk].sum()*conv,(V*uf)[mk].sum()*conv
W0,V0=tot(p0); print('central: soil %.1f hot %.1f veg %.1f net %.1f'%(S,W0,V0,S+W0+V0))
# --- refits on tower data
exec(open('/home/claude/enh_memo/fit_boot.py').read().split("p0=fit(m)")[0])
def enh(p): w,v=tot(p); return w+v
rows=[]
def add(comp,vals,note):
    lo,hi=np.percentile(vals,[2.5,97.5]) if len(vals)>3 else (min(vals),max(vals))
    rows.append(dict(component=comp,net_lo=S+lo if comp!='MeMo soil-sink class values' else lo,net_hi=S+hi if comp!='MeMo soil-sink class values' else hi,note=note))
# 1 coefficients: site-group bootstrap (existing)
E=np.array([enh(p) for p in B]); add('Model coefficients (site-group bootstrap)',E,'200 refits resampling site groups')
# 2 MeMo class uncertainty
add('MeMo soil-sink class values',Sb+W0+V0,'class SDs, drawn per class')
# 3 within-site GF ensemble spread (height pairs x approaches)
M=pd.read_csv('/home/claude/unc/member_means.csv'); M['dev']=(M.member_mean-M.groupby('SITE_ID').member_mean.transform('mean'))*12.011*86400/1000
devs={k:v.dev.values for k,v in M.groupby('SITE_ID')}
gfs=m.loc[m.method=='GF','SITE_ID'].unique(); print('GF sites with >1 member',sum(len(devs.get(x,[0]))>1 for x in gfs),'of',len(gfs))
rngm=np.random.default_rng(11); E3=[]
for b_ in range(100):
    mm=m.copy(); add_={x:rngm.choice(devs[x]) if x in devs else 0.0 for x in gfs}
    mm.loc[mm.method=='GF','flux']+=mm.loc[mm.method=='GF','SITE_ID'].map(add_).values
    E3.append(enh(fit(mm)))
E3=np.array(E3); add('Within-site GF ensemble spread (pairs × approaches)',E3,'100 refits; each GF site shifted by a randomly drawn ensemble member deviation')
# 4 interannual: resample years within sites
rng=np.random.default_rng(5); m['SY']=m.SITE_ID+'_'+m.Year.astype(str); E2=[]
sy=m.groupby('SITE_ID').SY.unique()
for b in range(100):
    parts=[]
    for s,ys in sy.items():
        for k,y in enumerate(rng.choice(ys,len(ys))): parts.append(m[m.SY==y].assign(SITE_ID=s))
    E2.append(enh(fit(pd.concat(parts))))
add('Interannual (years resampled within sites)',np.array(E2),'100 refits')
# 5 WAD2M handling
add('WAD2M overlap rule',[39.7-S,57.2-S],'hot spots all inside WAD2M (low) vs no hot-spot adjustment (high)')
# 6 extrapolation
w_in,v_in=tot(p0,inside); add('Extrapolation outside site domain',[w_in+v_in,W0+V0],'enhancement set to 0 outside the site domain (low) vs full model (high)')
wt,vt=tot(p0,~trop); add('Tropical extrapolation',[wt+vt,W0+V0],'enhancement set to 0 in the tropics (low) vs full model (high)')
R=pd.DataFrame(rows); R['range']=R.net_hi-R.net_lo
pd.set_option('display.width',250); print(R.round(1).to_string(index=False))
R.to_csv('/home/claude/rem/global_uncertainty_components_v3.csv',index=False)
# combined (coefficients x MeMo x interannual x GF offset band), Monte Carlo
k=np.random.default_rng(7)

mc=[Sb[k.integers(len(Sb))]+E[k.integers(len(E))]+(np.array(E2)[k.integers(len(E2))]-np.median(E2))+(E3[k.integers(len(E3))]-np.median(E3)) for _ in range(20000)]
np.savez('/home/claude/rem/unc_v3_draws.npz',Sb=Sb,E=E,E2=np.array(E2),E3=E3)
print('combined (coef + MeMo + interannual + GF member spread): median %.1f, 95%% %.1f to %.1f'%(np.median(mc),*np.percentile(mc,[2.5,97.5])))
