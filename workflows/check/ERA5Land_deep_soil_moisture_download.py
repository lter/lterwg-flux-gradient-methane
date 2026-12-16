import pandas as pd, json, urllib.request, time
c=pd.read_csv('neon_tower_coords.csv')
vars_='soil_moisture_0_to_7cm,soil_moisture_7_to_28cm,soil_moisture_28_to_100cm,soil_moisture_100_to_255cm'
out=[]
for r in c.itertuples():
    u=f"https://archive-api.open-meteo.com/v1/archive?latitude={r.lat}&longitude={r.lon}&start_date=2021-01-01&end_date=2026-10-31&hourly={vars_}&timezone=UTC"
    for i in range(5):
        try: d=json.loads(urllib.request.urlopen(u,timeout=120).read()); break
        except Exception as e: time.sleep(10*(i+1))
    h=pd.DataFrame(d['hourly']); h['time']=pd.to_datetime(h.time)
    mm=h.set_index('time').resample('MS').mean().reset_index(); mm['SITE_ID']=r.Site; out.append(mm)
    print(r.Site, len(h), flush=True); time.sleep(1.5)
pd.concat(out).to_csv('era5_deep_monthly.csv',index=False)
