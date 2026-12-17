import pandas as pd, json, urllib.request, time
c=pd.read_csv('/home/claude/ec/ec_sites.csv')
vars_='soil_moisture_0_to_7cm,soil_moisture_7_to_28cm,soil_moisture_28_to_100cm,soil_moisture_100_to_255cm'
out=[]
for r in c.itertuples():
    y0=int(max(r.y0,2000)); y1=int(min(r.y1,2025))
    u=f"https://archive-api.open-meteo.com/v1/archive?latitude={r.lat}&longitude={r.lon}&start_date={y0}-01-01&end_date={y1}-12-31&hourly={vars_}&timezone=UTC"
    d=None
    for i in range(6):
        try: d=json.loads(urllib.request.urlopen(u,timeout=180).read()); break
        except Exception as e: print(r.SITE_ID,'retry',i,str(e)[:60],flush=True); time.sleep(15*(i+1))
    if d is None: continue
    h=pd.DataFrame(d['hourly']); h['time']=pd.to_datetime(h.time)
    mm=h.set_index('time').resample('MS').mean().reset_index(); mm['SITE_ID']=r.SITE_ID; out.append(mm)
    print(r.SITE_ID,y0,y1,len(h),flush=True); time.sleep(3)
pd.concat(out).to_csv('ec_era5_deep_monthly.csv',index=False); print('done')
