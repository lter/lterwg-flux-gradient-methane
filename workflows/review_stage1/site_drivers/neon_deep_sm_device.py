import csv, json, urllib.request, time, sys
import os
rows=list(csv.DictReader(open(sys.argv[1])))[int(sys.argv[3]):int(sys.argv[4])]; new=not os.path.exists(sys.argv[2]); out=open(sys.argv[2],'a')
if new: out.write('SITE_ID,time,sm_28_100,sm_100_255\n')
for r in rows:
    y0=max(int(float(r['y0'])),2000); y1=min(int(float(r['y1'])),2026); ed='2026-10-31' if y1>=2026 else str(y1)+'-12-31'
    u=f"https://archive-api.open-meteo.com/v1/archive?latitude={r['lat']}&longitude={r['lon']}&start_date={y0}-01-01&end_date={ed}&daily=soil_moisture_28_to_100cm_mean,soil_moisture_100_to_255cm_mean&timezone=UTC&models=era5_land"
    d=None
    for i in range(6):
        try: d=json.loads(urllib.request.urlopen(u,timeout=180).read()); break
        except Exception as e: print(r['SITE_ID'],'retry',i,str(e)[:70],flush=True); time.sleep(20*(i+1))
    if d is None: continue
    dd=d['daily']; k=list(dd.keys())
    for t,a,b in zip(dd['time'],dd[k[1]],dd[k[2]]): out.write(f"{r['SITE_ID']},{t},{a},{b}\n")
    out.flush(); print(r['SITE_ID'],y0,y1,len(dd['time']),flush=True); time.sleep(1.5)
print('done',flush=True)
