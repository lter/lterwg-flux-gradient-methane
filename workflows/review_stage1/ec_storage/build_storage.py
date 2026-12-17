# Per-site EC CH4 storage inputs from AmeriFlux BASE.
# Single-point storage: S = rho_air * z * dC/dt  (nmol m-2 s-1), C in nmol mol-1, rho_air = PA/(R*T) mol m-3.
# Output keeps rho*dC/dt (per metre of measurement height) so z can be applied later.
import zipfile,os,io,sys,numpy as np,pandas as pd
A=os.path.expanduser('~/mnt/Ameriflux_CH4_Uplands')
S="CA-Cbo CA-HPC CA-Mtk CA-RSB CA-TVC US-A03 US-ABa US-ABb US-ABc US-ABd US-AMS US-BZS US-EML US-Ho1 US-ICh US-ICt US-NC2 US-NC5 US-NGC US-ONA US-PAS US-PFa US-Uaf".split()
meta=[]
for s in S:
    f=[x for x in os.listdir(A) if x.startswith('AMF_'+s+'_')][0]; z=zipfile.ZipFile(f"{A}/{f}")
    hh=[n for n in z.namelist() if '_BASE_' in n][0]
    d=pd.read_csv(z.open(hh),skiprows=2,na_values=[-9999])
    fc=[c for c in d.columns if c=='FCH4'] or [c for c in d.columns if c.startswith('FCH4_') and '_F' not in c and 'SSITC' not in c]
    sc=[c for c in d.columns if c=='SCH4' or (c.startswith('SCH4_') and '_F' not in c)]
    cc=[c for c in d.columns if c=='CH4'] or [c for c in d.columns if c=='CH4_1_1_1']
    pa=[c for c in d.columns if c in ('PA','PA_1_1_1')]; ta=[c for c in d.columns if c in ('TA','TA_1_1_1')] or [c for c in d.columns if c.startswith('TA_1_')]
    t=pd.to_datetime(d.TIMESTAMP_START.astype(str),format='%Y%m%d%H%M'); dt=(t.diff().dt.total_seconds().mode()[0])
    o=pd.DataFrame({'TIMESTAMP_START':d.TIMESTAMP_START,'FCH4_use':d[fc].mean(axis=1)})
    o['SCH4_rep']=d[sc].mean(axis=1) if sc else np.nan
    C=d[cc[0]].astype(float) if cc else pd.Series(np.nan,index=d.index)
    C=C.where(C.between(1500,6000))
    P=(d[pa[0]] if pa else pd.Series(np.nan,index=d.index)).astype(float); P=P.where(P.between(50,110)).fillna(P.median() if P.notna().any() else 101.325)
    T=(d[ta[0]] if ta else pd.Series(np.nan,index=d.index)).astype(float).interpolate(limit=4)
    rho=P*1000/(8.314*(T+273.15))
    dC=(C.shift(-1)-C.shift(1))/(2*dt)                 # centred difference, nmol mol-1 s-1
    one=(C.shift(-1)-C)/dt; dC=dC.fillna(one).fillna((C-C.shift(1))/dt)
    jump=(C.diff().abs()>300)|(C.diff(-1).abs()>300); dC[jump]=np.nan
    o['rho_dCdt']=rho*dC                               # nmol m-3 s-1  (x z in m -> nmol m-2 s-1)
    o['C']=C; o['dt_s']=dt
    o.to_csv(f'{s}_storage_inputs.csv.gz',index=False,compression='gzip')
    obs=o.FCH4_use.notna()
    meta.append(dict(site=s,fch4=fc,sch4=sc,ch4=cc,pa=pa,ta=ta,dt=dt,n_obs=int(obs.sum()),
        sch4_cov=float(o.SCH4_rep[obs].notna().mean()) if sc else 0, conc_cov=float(o.rho_dCdt[obs].notna().mean())))
    print(meta[-1],flush=True)
pd.DataFrame(meta).to_csv('storage_sources.csv',index=False)
