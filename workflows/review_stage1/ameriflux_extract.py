import zipfile,sys,os,pandas as pd,numpy as np
A,O=sys.argv[1],sys.argv[2]; sites=sys.argv[3].split(',')
for s in sites:
    out=f"{O}/{s}_HH.csv.gz"
    if os.path.exists(out): continue
    f=[x for x in os.listdir(A) if x.split('_')[1]==s][0]; z=zipfile.ZipFile(f"{A}/{f}")
    hh=[n for n in z.namelist() if '_BASE_' in n][0]
    d=pd.read_csv(z.open(hh),skiprows=2,na_values=[-9999])
    fc=[c for c in d.columns if c=='FCH4'] or [c for c in d.columns if c.startswith('FCH4_') and '_F' not in c and 'SSITC' not in c]
    if not fc: print(s,'NO FCH4'); continue
    d['FCH4_use']=d[fc].mean(axis=1)   # average replicate FCH4 columns if several
    keep=['TIMESTAMP_START','FCH4_use','USTAR']+[c for c in d.columns if c.split('_')[0] in ('TA','SWC','TS','P')][:6]
    d=d[[c for c in keep if c in d.columns]]
    step=1800 if hh.split('_')[3]=='HH' else 3600
    d['FCH4_mgC_30min']=d.FCH4_use*1800*12.011e-6   # rate expressed per 30 min
    d['res_s']=step
    d.to_csv(out,index=False,compression='gzip')
    print(s,hh.split('_')[3],str(d.TIMESTAMP_START.iloc[0])[:4],str(d.TIMESTAMP_START.iloc[-1])[:4],'obs',int(d.FCH4_use.notna().sum()),'cols',fc,flush=True)
