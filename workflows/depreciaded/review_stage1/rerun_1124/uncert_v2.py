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
# 3 GF additive offset
out=[]
for d in [-5.86,-0.25,2.25,4.93,5.86]:
    mm=m.copy(); mm.loc[mm.method=='GF','flux']+=d; p=fit(mm); out.append((d,enh(p),p))
    print('GF offset %+.2f mg C/d -> params'%d,np.round(p,2),'enh %.1f'%out[-1][1])
add('GF additive offset ±2.14 g C m⁻² yr⁻¹',[o[1] for o in out if abs(abs(o[0])-5.86)<.01],'GF tower fluxes shifted by ±5.86 mg C m⁻² d⁻¹, refit')
add('GF additive offset, pooled intercept CI (−0.09 to +1.80 g)',[o[1] for o in out if o[0] in (-0.25,4.93)],'shifted by −0.25 to +4.93 mg C m⁻² d⁻¹, refit')
print('intercept central +2.25 mg/d enh',[o[1] for o in out if o[0]==2.25])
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
R.to_csv('/home/claude/rem/global_uncertainty_components_v2.csv',index=False)
# combined (coefficients x MeMo x interannual x GF offset band), Monte Carlo
k=np.random.default_rng(7)
gf=np.array([o[1] for o in out if abs(abs(o[0])-5.86)<.01]); 
mc=[Sb[k.integers(len(Sb))]+E[k.integers(len(E))]+(np.array(E2)[k.integers(len(E2))]-np.median(E2))+k.uniform(gf.min(),gf.max())-(W0+V0) for _ in range(20000)]
print('combined (coef + MeMo + interannual + GF band): median %.1f, 95%% %.1f to %.1f'%(np.median(mc),*np.percentile(mc,[2.5,97.5])))
