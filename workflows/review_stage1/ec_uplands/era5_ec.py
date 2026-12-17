import pandas as pd, json, urllib.request, time, os
s=pd.read_csv('ec_sites.csv')
V='temperature_2m,soil_temperature_0_to_7cm,soil_moisture_0_to_7cm,soil_moisture_7_to_28cm,precipitation,shortwave_radiation,vapour_pressure_deficit'
for r in s.itertuples():
    out=f'era5_{r.SITE_ID}.csv'
    if os.path.exists(out): continue
    end=f"{int(r.y1)}-12-31" if r.y1<2026 else "2026-10-31"
    u=f"https://archive-api.open-meteo.com/v1/archive?latitude={r.lat}&longitude={r.lon}&start_date={int(r.y0)-1}-12-24&end_date={end}&hourly={V}&timezone=GMT"
    for i in range(8):
        try: d=json.loads(urllib.request.urlopen(u,timeout=180).read()); break
        except Exception as e: print('retry',r.SITE_ID,e,flush=True); time.sleep(30*(i+1))
    pd.DataFrame(d['hourly']).to_csv(out,index=False); print(r.SITE_ID,flush=True); time.sleep(5)
print('DONE')
