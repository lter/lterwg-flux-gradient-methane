import json, io, urllib.request, pandas as pd, time, os
T=open('.neon_token').read().strip(); H={'X-API-Token':T}
def get(u): return urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=120).read()
os.makedirs('neon/mega',exist_ok=True)
for prod in ['DP1.10066.001','DP1.00096.001']:
    p=json.loads(get(f'https://data.neonscience.org/api/v0/products/{prod}'))['data']
    for s in p['siteCodes']:
        for mon in s['availableMonths']:
            try: j=json.loads(get(f'https://data.neonscience.org/api/v0/data/{prod}/{s["siteCode"]}/{mon}?package=expanded'))['data']
            except Exception as e:
                try: j=json.loads(get(f'https://data.neonscience.org/api/v0/data/{prod}/{s["siteCode"]}/{mon}?package=basic'))['data']
                except Exception: print('fail',prod,s['siteCode'],mon); continue
            for f in j['files']:
                if f['name'].endswith('.csv') and not any(k in f['name'] for k in ['variables','validation','readme','categoricalCodes']):
                    tab=f['name'].split('.')[-4] if 'NEON' in f['name'] else f['name']
                    fn=f"neon/mega/{prod}_{s['siteCode']}_{mon}_{f['name'].split('.')[6] if f['name'].count('.')>7 else f['name']}"
                    if not os.path.exists(fn): open(fn,'wb').write(get(f['url']))
        print(prod, s['siteCode'], flush=True)
