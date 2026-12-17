import zipfile,sys,os,pandas as pd,numpy as np
D,O=sys.argv[1],sys.argv[2]; sites=sys.argv[3].split(',')
for s in sites:
    out=f"{O}/{s}_HH.csv.gz"
    if os.path.exists(out): continue
    fs=[f"{D}/{t}/{f}" for t in ['FLUXNET_CH4_T1','FLUXNET_CH4_T2'] for f in os.listdir(f"{D}/{t}") if f.split('_')[1]==s]
    f=sorted(fs,key=os.path.basename)[0]; z=zipfile.ZipFile(f); hh=[n for n in z.namelist() if '_HH_' in n][0]
    d=pd.read_csv(z.open(hh),na_values=[-9999])
    keep=['TIMESTAMP_START','FCH4','FCH4_F','FCH4_F_ANNOPTLM_QC','TA_F','P_F','SW_IN_F','VPD_F','USTAR']+[c for c in d.columns if c.startswith('SWC_') or c.startswith('TS_')][:4]
    d=d[[c for c in keep if c in d.columns]].copy()
    d['FCH4_mgC_30min']=d.FCH4*1800*12.011e-6
    d.to_csv(out,index=False,compression='gzip')
    print(s, os.path.basename(f), len(d), 'obs', int(d.FCH4.notna().sum()), flush=True)
