"""
00_map_fix.py -- correct tower mean annual precipitation (MAP) and the MeMo classes that depend on it.

Problem (found 2026-12-16): the half-hourly ERA5-Land tables repeat each hourly precipitation value in both half-hours,
and site MAP was computed by summing them, so MAP is doubled at every tower with half-hourly records (all but US-PFa,
whose records are hourly). MeMo classes use MAP (forests with MAT > 20 C: evergreen if MAP >= 1500 mm, else
deciduous), and the Fig. 3 aridity grouping uses MAP.
Fix: MAP_corrected = MAP / 2 for half-hourly towers; MeMo class and value recomputed with the same rule
(memo_baseline/memo.py). Writes corrected copies; the original files are not changed:
  sites_memo_mapfix.csv  (MAP, lMAP, memo_class2, soil_sink_MeMo2, memo_sd, delta_MeMo2 replaced; originals kept as *_orig)
  monthly_mapfix.pkl     (soil_sink_MeMo2 and its historical alias soil_sink_SMUD replaced)
Env: SITES_MEMO, MONTHLY_PKL, EC_DAILY (ec_daily_observed.csv.gz), MEMO_VALUES (process_model_upland_CH4_uptake_values.csv),
     OUT
"""
import os, numpy as np, pandas as pd
OUT = os.environ.get('OUT', 'revision_v3')
M = pd.read_csv(os.environ['MEMO_VALUES']).set_index('ecosystem_class')
def memo_class(eco, mat, map_, tundra):          # same rule as review_stage1/memo_baseline/memo.py
    if tundra: return 'Tundra'
    if eco == 'Forest':
        if mat < 2: return 'Boreal evergreen forest'
        if mat > 20: return 'Tropical evergreen forest' if map_ >= 1500 else 'Tropical deciduous forest'
        return 'Temperate deciduous forest'
    if eco == 'Grassland': return 'Savanna' if mat > 20 else 'Grassland/steppe'
    if eco == 'Shrubland': return 'Open shrubland'
    return 'Tundra' if eco == 'Tundra' else 'Grassland/steppe'
sm = pd.read_csv(os.environ['SITES_MEMO'])
eco = sm.set_index('SITE_ID').EcoType
steps = pd.read_csv(os.environ['EC_DAILY'], usecols=['SITE_ID', 'step_per_day']).drop_duplicates('SITE_ID').set_index('SITE_ID').step_per_day
tundra = sm.memo_class2.eq('Tundra')
check = [memo_class(eco[s], t, p, u) for s, t, p, u in zip(sm.SITE_ID, sm.MAT, sm.MAP, tundra)]
assert (pd.Series(check, index=sm.index) == sm.memo_class2).all(), 'rule does not reproduce the existing classes'
for c in ['MAP', 'lMAP', 'memo_class2', 'soil_sink_MeMo2', 'memo_sd', 'delta_MeMo2']: sm[c + '_orig'] = sm[c]
hourly = sm.SITE_ID.map(steps).eq(24)
sm['MAP'] = np.where(hourly, sm.MAP, sm.MAP / 2); sm['lMAP'] = np.log10(sm.MAP.clip(lower=10))
sm['memo_class2'] = [memo_class(eco[s], t, p, u) for s, t, p, u in zip(sm.SITE_ID, sm.MAT, sm.MAP, tundra)]
sm['soil_sink_MeMo2'] = sm.memo_class2.map(M.daily_mgC_m2_day); sm['memo_sd'] = sm.memo_class2.map(M.daily_sd_mgC_m2_day)
sm['delta_MeMo2'] = sm.flux - sm.soil_sink_MeMo2
sm.to_csv(f'{OUT}/sites_memo_mapfix.csv', index=False)
ch = sm[sm.memo_class2 != sm.memo_class2_orig]
print('MAP halved at', int((~hourly).sum()), 'towers; unchanged (hourly records):', sm[hourly].SITE_ID.tolist())
print('MeMo class changed at', len(ch), 'sites:'); print(ch[['SITE_ID', 'MAT', 'MAP_orig', 'MAP', 'memo_class2_orig', 'memo_class2', 'soil_sink_MeMo2_orig', 'soil_sink_MeMo2']].round(3).to_string(index=False))
m = pd.read_pickle(os.environ['MONTHLY_PKL'])
new = m.SITE_ID.map(sm.set_index('SITE_ID').soil_sink_MeMo2)
m['soil_sink_MeMo2'] = new; m['soil_sink_SMUD'] = new   # historical alias holds MeMo (see 06 README note)
m.to_pickle(f'{OUT}/monthly_mapfix.pkl'); print('monthly rows updated:', int(new.notna().sum()), 'of', len(m))
