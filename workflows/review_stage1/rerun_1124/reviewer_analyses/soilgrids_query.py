import pandas as pd, json, urllib.request, time
m=pd.read_csv('sites71.csv'); out=[]
for r in m.itertuples():
    u=f'https://rest.isric.org/soilgrids/v2.0/properties/query?lon={r.lon}&lat={r.lat}&property=soc&property=clay&property=sand&property=bdod&property=ocd&depth=0-5cm&depth=5-15cm&depth=15-30cm&value=mean'
    for k in range(4):
        try: j=json.loads(urllib.request.urlopen(u,timeout=60).read()); break
        except Exception as ex: print('retry',r.SITE_ID,ex,flush=True); time.sleep(30)
    else: continue
    row={'SITE_ID':r.SITE_ID}
    for L in j['properties']['layers']:
        f=L['unit_measure']['d_factor']
        for dd in L['depths']: row[f"{L['name']}_{dd['label']}"]=None if dd['values']['mean'] is None else dd['values']['mean']/f
    out.append(row); print(r.SITE_ID,flush=True); time.sleep(13)
    pd.DataFrame(out).to_csv('soilgrids_props.csv',index=False)
