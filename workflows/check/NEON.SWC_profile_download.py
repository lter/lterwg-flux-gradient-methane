import json, io, os, sys, time, urllib.request, pandas as pd, numpy as np
from concurrent.futures import ThreadPoolExecutor
T=open('.neon_token').read().strip(); H={'X-API-Token':T}
def get(url, tries=4):
    for i in range(tries):
        try:
            return urllib.request.urlopen(urllib.request.Request(url,headers=H),timeout=90).read()
        except Exception as e:
            time.sleep(2*(i+1)); err=e
    raise err
m=pd.read_csv('neon_month_sign.csv')[['SITE_ID','Year','month']].drop_duplicates()
jobs=[(r.SITE_ID,int(r.Year),int(r.month)) for r in m.itertuples()]
os.makedirs('neon/swc',exist_ok=True); os.makedirs('neon/pos',exist_ok=True)
def one(job):
    s,y,mo=job; out=f'neon/swc/{s}_{y}-{mo:02d}.csv'
    if os.path.exists(out): return 'skip'
    try: j=json.loads(get(f'https://data.neonscience.org/api/v0/data/DP1.00094.001/{s}/{y}-{mo:02d}?package=basic'))['data']
    except Exception as e: open(out,'w').write(''); return 'nodata'
    if not j or not j.get('files'): open(out,'w').write(''); return 'nodata'
    f=j['files']; rows=[]
    pos=[x for x in f if 'sensor_positions' in x['name']]
    if pos:
        pf=f'neon/pos/{s}_{y}-{mo:02d}.csv'
        if not os.path.exists(pf): open(pf,'wb').write(get(pos[0]['url']))
    for x in f:
        n=x['name']
        if 'SWS_30_minute' not in n: continue
        hv=n.split('DP1.00094.001.')[1].split('.')[:2]; hor,ver=hv
        if hor not in ('001','002','003'): continue
        try: d=pd.read_csv(io.BytesIO(get(x['url'])),usecols=['startDateTime','VSWCMean','VSWCFinalQF'])
        except Exception: continue
        d=d[(d.VSWCFinalQF==0)&np.isfinite(d.VSWCMean)]
        if d.empty: continue
        d['date']=d.startDateTime.str[:10]
        g=d.groupby('date').VSWCMean.agg(['mean','size']).reset_index()
        g['HOR']=hor; g['VER']=ver; rows.append(g)
    (pd.concat(rows) if rows else pd.DataFrame()).to_csv(out,index=False); return 'ok'
with ThreadPoolExecutor(8) as ex:
    for i,r in enumerate(ex.map(one,jobs)):
        if i%100==0: print(i,len(jobs),r,time.strftime('%H:%M:%S'),flush=True)
print('DONE',flush=True)
