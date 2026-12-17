"""
17a_global_points_mapfix.py -- carry the precipitation fix (00_map_fix.py) into the global points of the thought
experiment. Refits the wet-area + vegetation model (same function as 17_global_table_and_class_estimate.py) on the
original site-month table and on monthly_mapfix.pkl, and rescales the stored global wet-area (W, Wt) and vegetation
(V, Vt) terms by the ratio of the new to the old central coefficients; net = St + Wt + Vt.
This was first done in a notebook cell on 2026-12-16; this script reproduces it.
Env: MONTHLY_PKL_ORIG (snapshot monthly.pkl), MONTHLY_PKL (monthly_mapfix.pkl), GLOBAL_POINTS_ORIG, GLOBAL_AOA_ORIG, OUT.
Writes global_points_terms_mapfix.csv, global_points_aoa_mapfix.csv, full_params_mapfix.npy.
"""
import os, numpy as np, pandas as pd
from scipy.optimize import least_squares
OUT = os.environ.get('OUT', 'revision_v3')
fT = lambda T, q: np.where(T < 0, 0.1, q ** ((T - 15) / 10))
def fit(d):
    w = 1 / d.groupby('SITE_ID').flux.transform('size').values
    def res(p):
        a, c1, c2, q = p; f = fT(d['T'].values, q)
        return np.sqrt(w) * (d.flux.values - (d.soil_sink_MeMo2.values + a * d.wet_land.values * f + (c1 * d.LAI_rel.values * d.reach.values + c2 * d.LAI_rel.values * d.wet_land.values) * f))
    return least_squares(res, [10, 2, 10, 2], bounds=([0, 0, 0, 1], [500, 500, 500, 5]), loss='soft_l1', f_scale=1.0).x
def load(p):
    m = pd.read_pickle(p)
    if 'soil_sink_MeMo2' not in m: m = m.assign(soil_sink_MeMo2=m.soil_sink_SMUD)   # historical name, MeMo values
    return m.dropna(subset=['flux', 'T', 'LAI_rel', 'reach']).reset_index(drop=True)
p_old, p_new = fit(load(os.environ['MONTHLY_PKL_ORIG'])), fit(load(os.environ['MONTHLY_PKL']))
assert p_old[2] < 1e-6 and p_new[2] < 1e-6 and abs(p_old[3] - p_new[3]) < 1e-6, 'rescaling assumes c_wetplant = 0 and unchanged q10'
kW, kV = p_new[0] / p_old[0], p_new[1] / p_old[1]
G = pd.read_csv(os.environ['GLOBAL_POINTS_ORIG']); A = pd.read_csv(os.environ['GLOBAL_AOA_ORIG'])
G['W'] *= kW; G['V'] *= kV; A['Wt'] *= kW; A['Vt'] *= kV; A['net'] = A.St + A.Wt + A.Vt
G.to_csv(f'{OUT}/global_points_terms_mapfix.csv', index=False); A.to_csv(f'{OUT}/global_points_aoa_mapfix.csv', index=False)
np.save(f'{OUT}/full_params_mapfix.npy', p_new)
print('old fit', np.round(p_old, 4), '| new fit', np.round(p_new, 4), '| W x', round(kW, 6), 'V x', round(kV, 6))
