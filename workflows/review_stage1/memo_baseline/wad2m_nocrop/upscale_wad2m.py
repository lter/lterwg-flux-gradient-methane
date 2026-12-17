import numpy as np,pandas as pd
src=open('upscale.py').read().split("rows=[]")[0]
exec(src)                                   # builds g, terms, conv, B, p0, Sdraw, subsets
F=pd.read_csv('global_points_terms_wad2m.csv')[['Fw_mean','Fw_max']].values
assert len(F)==len(g)
g['Fw_mean'],g['Fw_max']=F[:,0],F[:,1]
wet0=g.wet_land.values.copy()
def run(fwcol,hot):
    fw=g[fwcol].values; uf=1-fw
    g['wet_land']={'none':wet0,'excess':np.maximum(0,wet0-fw),'drop':0*wet0}[hot]
    W,V=terms(p0); bW=[];bV=[]
    for p in B:
        w,v=terms(p); bW.append(w*uf); bV.append(v*uf)
    bW=np.array(bW); bV=np.array(bV); S=g.S.values*uf; bS=Sdraw*uf
    out=[]
    for lab,mk in subsets:
        out.append(dict(variant=f'{fwcol}|{hot}',subset=lab,upland_area_Mkm2=(uf[mk]).sum()*a_pt_eff/1e12,removed_wad2m_Mkm2=(fw[mk]).sum()*a_pt_eff/1e12,
            soil_sink=S[mk].sum()*conv,soil_lo=np.percentile(bS[:,mk].sum(1)*conv,2.5),soil_hi=np.percentile(bS[:,mk].sum(1)*conv,97.5),
            hotspots=(W*uf)[mk].sum()*conv,hot_lo=np.percentile(bW[:,mk].sum(1)*conv,2.5),hot_hi=np.percentile(bW[:,mk].sum(1)*conv,97.5),
            veg=(V*uf)[mk].sum()*conv,veg_lo=np.percentile(bV[:,mk].sum(1)*conv,2.5),veg_hi=np.percentile(bV[:,mk].sum(1)*conv,97.5)))
    g['wet_land']=wet0
    return out
R=[]
for fwcol in ['Fw_mean','Fw_max']:
    for hot in ['none','excess','drop']: R+=run(fwcol,hot)
R=pd.DataFrame(R); R['net']=R.soil_sink+R.hotspots+R.veg
R.to_csv('global_terms_wad2m.csv',index=False)
pd.set_option('display.width',250)
print(R[R.subset=='All uplands'].round(1).to_string(index=False))
print(R[R.variant=='Fw_mean|excess'].round(1).to_string(index=False))
