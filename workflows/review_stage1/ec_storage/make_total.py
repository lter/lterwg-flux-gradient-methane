# Build EC total CH4 flux = turbulent FCH4 + storage, per site, and write new ec/{site}.csv.gz inputs.
# Storage source priority: (1) reported SCH4; (2) single-point rho*z*dC/dt with z = CH4 (or FCH4) measurement height;
# gaps in storage at observed FCH4 half-hours filled with the site's month x hour mean storage (flagged).
import pandas as pd,numpy as np,glob,os,sys,shutil
U='/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/review_stage1/ec_storage'
H=pd.read_csv(sys.argv[1])            # measurement heights (AmeriFlux Measurement Height product)
H.columns=[c.strip() for c in H.columns]
EC='/home/claude/ec'; os.makedirs('/home/claude/ec_turb',exist_ok=True)
out=[]
for f in sorted(glob.glob(f'{U}/*_storage_inputs.csv.gz')):
    s=os.path.basename(f).split('_storage')[0]
    st=pd.read_csv(f)
    h=H[(H.Site_ID==s)&(H.Variable.str.match(r'^CH4(_1_1_1)?$'))]
    if h.empty: h=H[(H.Site_ID==s)&(H.Variable.str.match(r'^FCH4(_1_1_1)?$'))]
    z=float(h.sort_values('Start_Date').Height.iloc[-1]) if len(h) else np.nan
    st['S_conc']=st.rho_dCdt*z
    OVERRIDE={'US-ONA'}   # reported SCH4 uncorrelated with own concentration (r=0.03), extremes +-900: use single-point
    use_rep=st.SCH4_rep.notna().any() and s not in OVERRIDE
    st['S']=st.SCH4_rep if use_rep else st.S_conc
    t=pd.to_datetime(st.TIMESTAMP_START.astype(str),format='%Y%m%d%H%M'); st['m']=t.dt.month; st['hh']=t.dt.hour
    clim=st.groupby(['m','hh']).S.transform('mean')
    obs=st.FCH4_use.notna(); filled=obs&st.S.isna()&clim.notna()
    st.loc[filled,'S']=clim[filled]; st['S']=st.S.where(~(obs&st.S.isna()),0.0)   # no storage info at all -> 0
    src=pd.read_csv(f'{EC}/{s}.csv.gz') if not os.path.exists(f'/home/claude/ec_turb/{s}.csv.gz') else pd.read_csv(f'/home/claude/ec_turb/{s}.csv.gz')
    if not os.path.exists(f'/home/claude/ec_turb/{s}.csv.gz'): shutil.copy(f'{EC}/{s}.csv.gz',f'/home/claude/ec_turb/{s}.csv.gz')
    m=src.merge(st[['TIMESTAMP_START','S']],on='TIMESTAMP_START',how='left')
    res=st.dt_s.iloc[0]
    m['SCH4_mgC_30min']=m.S*1800*12.011e-6           # same per-30-min rate convention as FCH4_mgC_30min (all sites)
    m['FCH4_turb_mgC_30min']=m.FCH4_mgC_30min
    m['FCH4_mgC_30min']=m.FCH4_turb_mgC_30min+m.SCH4_mgC_30min.fillna(0)
    m.drop(columns=['S']).to_csv(f'{EC}/{s}.csv.gz',index=False,compression='gzip')
    o=m.FCH4_turb_mgC_30min.notna()
    out.append(dict(site=s,source='reported SCH4' if use_rep else 'single-point',z_m=z,n_obs=int(o.sum()),
        share_storage_direct=float(((st.SCH4_rep if use_rep else st.S_conc).notna()&obs).sum()/obs.sum()),share_climfill=float(filled.sum()/obs.sum()),
        mean_turb=m.FCH4_turb_mgC_30min[o].mean(),mean_stor=m.SCH4_mgC_30min[o].mean(),mean_total=m.FCH4_mgC_30min[o].mean()))
R=pd.DataFrame(out); R.to_csv('storage_summary.csv',index=False); pd.set_option('display.width',220); print(R.round(4).to_string())
