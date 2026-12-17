import zipfile,sys,os,pandas as pd,numpy as np
AF,FX,O=sys.argv[1],sys.argv[2],sys.argv[3]; sites=sys.argv[4].split(','); os.makedirs(O,exist_ok=True)
def pick(cols,pref):
    exact=[c for c in cols if c==pref]
    if exact: return exact
    return [c for c in cols if c.startswith(pref+'_') and not any(t in c for t in ['SSITC','_F','QC','RANDUNC','_SD','_N'])]
for s in sites:
    out=f"{O}/{s}_LE.csv.gz"
    if os.path.exists(out): continue
    af=[x for x in os.listdir(AF) if x.startswith('AMF_') and x.split('_')[1]==s]
    if af:
        z=zipfile.ZipFile(f"{AF}/{af[0]}"); hh=[n for n in z.namelist() if '_BASE_' in n][0]
        d=pd.read_csv(z.open(hh),skiprows=2,na_values=[-9999]); src='BASE'
        o=pd.DataFrame({'TIMESTAMP_START':d.TIMESTAMP_START})
        for v in ['LE','FC','NEE','SW_IN','GPP','RECO','H']:
            c=pick(d.columns,v)
            if c: o[v]=d[c].mean(axis=1)
    else:
        fs=[f"{FX}/{t}/{f}" for t in ['FLUXNET_CH4_T1','FLUXNET_CH4_T2'] for f in os.listdir(f"{FX}/{t}") if f.split('_')[1]==s]
        z=zipfile.ZipFile(sorted(fs,key=os.path.basename)[0]); hh=[n for n in z.namelist() if '_HH_' in n][0]
        d=pd.read_csv(z.open(hh),na_values=[-9999]); src='FLUXNET-CH4'
        o=pd.DataFrame({'TIMESTAMP_START':d.TIMESTAMP_START})
        for v,c in [('LE','LE'),('LE_F','LE_F'),('NEE','NEE'),('SW_IN','SW_IN_F'),('GPP','GPP_NT'),('GPP_DT','GPP_DT'),('RECO','RECO_NT'),('H','H')]:
            if c in d.columns: o[v]=d[c]
    o.to_csv(out,index=False,compression='gzip')
    print(s,src,len(o),{c:int(o[c].notna().sum()) for c in o.columns if c!='TIMESTAMP_START'},flush=True)
