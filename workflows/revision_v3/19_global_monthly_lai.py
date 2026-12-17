"""
19_global_monthly_lai.py -- rebuild the monthly MODIS LAI climatology at the 4,537 global upland points
(replaces glob_lai_monthly.csv, which was not kept). Same method as review_stage1/global_upscale_terms/prep_global.py
(step 'lai'): MCD15A2H v061 from Microsoft Planetary Computer, the composite starting 9-20 of each month in 2020,
mean of vegetated 500 m pixels in a 3x3 window around each point (fill values > 100 dropped, scale 0.1).
Usage: python 19_global_monthly_lai.py GLOBAL_POINTS_CSV OUT_CSV [MAX_TILES]
"""
import sys, time, numpy as np, pandas as pd, rasterio, concurrent.futures as cf
import pystac_client, planetary_computer as pc
from rasterio.warp import transform
pts, out = sys.argv[1], sys.argv[2]; max_tiles = int(sys.argv[3]) if len(sys.argv) > 3 else None
g = pd.read_csv(pts)[['lat', 'lon']].reset_index().rename(columns={'index': 'i'}).set_index('i')
cat = pystac_client.Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)
R = 6371007.181; T = 1111950.5197
x = R * np.radians(g.lon) * np.cos(np.radians(g.lat)); y = R * np.radians(g.lat)
g['h'] = np.floor((x + 20015109.354) / T).astype(int); g['v'] = np.floor((10007554.677 - y) / T).astype(int)
tiles = list(g.groupby(['h', 'v']).groups)
if max_tiles: tiles = tiles[:max_tiles]
jobs = [(hv, m) for hv in tiles for m in range(1, 13)]
def run(job):
    (h, v), m = job; d = g[(g.h == h) & (g.v == v)]; r0 = d.iloc[0]; its = []
    for _ in range(4):
        try:
            its = [it for it in cat.search(collections=['modis-15A2H-061'], intersects={'type': 'Point', 'coordinates': [r0.lon, r0.lat]},
                                           datetime=f'2020-{m:02d}-09/2020-{m:02d}-20').items() if it.id.startswith('MCD') and f'h{h:02d}v{v:02d}' in it.id]
            break
        except Exception: time.sleep(5)
    if not its: return {}
    res = {}
    try:
        with rasterio.open(pc.sign(its[0].assets['Lai_500m'].href)) as ds:
            xs, ys = transform('EPSG:4326', ds.crs, list(d.lon), list(d.lat))
            for i, xx, yy in zip(d.index, xs, ys):
                row, col = ds.index(xx, yy)
                a = ds.read(1, window=((row - 1, row + 2), (col - 1, col + 2)), boundless=True, fill_value=255).astype(float)
                veg = a[a <= 100]; res[(i, m)] = veg.mean() * 0.1 if veg.size else 0.0
    except Exception as e: print('fail', h, v, m, type(e).__name__, flush=True)
    return res
allres = {}
with cf.ThreadPoolExecutor(16) as ex:
    for k, o in enumerate(ex.map(run, jobs)):
        allres.update(o)
        if k % 300 == 0: print('jobs', k, 'of', len(jobs), flush=True)
s = pd.Series(allres); s.index = pd.MultiIndex.from_tuples(s.index, names=['i', 'month'])
s.rename('LAI').reset_index().to_csv(out, index=False)
print('points with >= 10 months:', int((s.groupby(level=0).size() >= 10).sum()), 'of', len(g))
