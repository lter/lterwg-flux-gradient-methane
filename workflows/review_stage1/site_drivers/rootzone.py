import pandas as pd,numpy as np
P=pd.read_csv('site_soilgrids_profile.csv')
D=[('0-5cm',0,.05),('5-15cm',.05,.15),('15-30cm',.15,.30),('30-60cm',.30,.60),('60-100cm',.60,1.0),('100-200cm',1.0,2.0)]
g=pd.concat([pd.read_csv('/home/claude/gw/site_gw_root.csv').rename(columns={'Site':'SITE_ID','root_depth_m':'root_mm'})[['SITE_ID','wtd_m','root_mm']],pd.read_csv('/home/claude/gw/ec_site_wtd_root.csv')[['SITE_ID','wtd_m','root_mm']]])
g['root_m']=g.root_mm/1000
def sr(S,C,OM):  # Saxton & Rawls 2006: theta33, theta1500
    t15=-0.024*S+0.487*C+0.006*OM+0.005*S*OM-0.013*C*OM+0.068*S*C+0.031; t15=t15+(0.14*t15-0.02)
    t33=-0.251*S+0.195*C+0.011*OM+0.006*S*OM-0.027*C*OM+0.452*S*C+0.299; t33=t33+(1.283*t33**2-0.374*t33-0.015)
    return t33,t15
rows=[]
for r in P.itertuples(index=False):
    r=r._asdict(); L=[]
    for lab,a,b in D:
        k=lab.replace('-','_').replace('cm','cm')
        cl=r[f'clay_{lab}'.replace('-','_')] if f'clay_{lab}'.replace('-','_') in r else None
    rows.append(r)
P.columns=[c.replace('-','_') for c in P.columns]
out=[]
for _,r in P.iterrows():
    lay=[]
    for lab,a,b in D:
        l=lab.replace('-','_'); S=r[f'sand_{l}']/1000; C=r[f'clay_{l}']/1000; BD=r[f'bdod_{l}']/100; OM=min(r[f'soc_{l}']/10*1.724/10,8); CF=r[f'cfvo_{l}']/1000
        phi=1-BD/2.65; t33,t15=sr(S,C,OM)
        lay.append(dict(top=a,bot=b,clay=C*100,sand=S*100,bd=BD,om=OM,cf=CF*100,phi=phi,fc=t33,wp=t15,afp=phi-t33))
    lay=pd.DataFrame(lay); out.append((r.SITE_ID,lay))
prof=[]
for sid,lay in out:
    gr=g[g.SITE_ID==sid]; root=float(gr.root_m.iloc[0]) if len(gr) and pd.notna(gr.root_m.iloc[0]) else 1.0
    wtd=float(gr.wtd_m.iloc[0]) if len(gr) and pd.notna(gr.wtd_m.iloc[0]) else np.nan
    zr=float(np.clip(root,0.3,2.0))
    w=np.clip(np.minimum(lay.bot,zr)-lay.top,0,None); w=w/w.sum()
    rz={f'rz_{v}':float((lay[v]*w).sum()) for v in ['clay','sand','bd','om','cf','phi','fc','wp','afp']}
    top=lay.iloc[:3]; sub=lay.iloc[5]
    rz.update(SITE_ID=sid,rz_depth_m=zr,clay_contrast=sub.clay-top.clay.mean(),bd_sub=sub.bd,afp_min_profile=float(lay.afp.min()),
              afp_sub=sub.afp,phi_sub=sub.phi,fc_sub=sub.fc,restrictive_layer=bool((sub.clay-top.clay.mean()>=10) or sub.bd>=1.6),
              wt_within_2m=bool(wtd<=2) if pd.notna(wtd) else False)
    prof.append(rz)
R=pd.DataFrame(prof); R.to_csv('site_rootzone_soil.csv',index=False)
lays=pd.concat([l.assign(SITE_ID=s) for s,l in out]); lays.to_csv('site_soil_layers_derived.csv',index=False)
print(R.describe().round(3).T[['mean','min','50%','max']])
