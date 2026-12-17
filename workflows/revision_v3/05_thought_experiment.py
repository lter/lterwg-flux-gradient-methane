"""05_thought_experiment.py: what tower departures would mean globally, as a thought experiment.

No model is refit. Uses the existing global upland points (glob_memo/global_points_terms_wad2m_adj.csv:
4,537 area-weighted points, non-cropland uplands, WAD2M wetland area removed; S = MeMo soil sink,
W = wet-area hot-spot term, V = vegetation-associated term, mg C m-2 d-1) and the AOA flags.
Scenarios:
  soil sink alone; full extrapolation of both terms (the earlier Table 1); terms only inside the AOA;
  hot spots only; vegetation term only where roots reach the water table (reach > 0.5);
  and the uniform departure that would cancel the soil sink, compared with measured departures.
Conversion: Tg CH4 yr-1 = flux x 365 x area (m2) x 1e-15 x 16.04/12.01.
"""
import os, numpy as np, pandas as pd
OUT = os.environ.get('OUT', 'revision_v3')
P = pd.read_csv(os.environ['GLOBAL_POINTS']); A = pd.read_csv(os.environ['GLOBAL_AOA'])
S = pd.read_csv(f'{OUT}/site_departures_indexed.csv', index_col='SITE_ID')
assert len(P) == len(A) and np.allclose(P.lat, A.lat) and np.allclose(P.lon, A.lon)
area = A.A.values * 1e12                                  # upland area per point (million km2 -> m2), WAD2M wetland removed
conv = 365 * 1e-15 * 16.04 / 12.01
Tg = lambda f: float(np.sum(f * area) * conv)
inside = A.aoa_model_all.astype(bool).values         # area of applicability used in the manuscript (78%)
inside_neon = A.aoa_model_neon.astype(bool).values   # same, NEON towers only
reach = (P.reach > 0.5).values
wet = (P.wet_land > 0).values
St, Wt, Vt = A.St.values, A.Wt.values, A.Vt.values         # per-point Tg CH4 yr-1, as summed for Table 1
sc = [
 ('Soil sink alone (MeMo)', St.sum()),
 ('Both terms everywhere (earlier Table 1)', (St + Wt + Vt).sum()),
 ('Both terms only inside the AOA', (St + (Wt + Vt) * inside).sum()),
 ('Both terms only inside the NEON-only AOA', (St + (Wt + Vt) * inside_neon).sum()),
 ('Hot spots only', (St + Wt).sum()),
 ('Hot spots + vegetation term only where roots reach the water table', (St + Wt + Vt * reach).sum()),
]
R = pd.DataFrame(sc, columns=['scenario', 'Tg_CH4_yr'])
per_unit = Tg(np.ones(len(P)))                             # Tg CH4 yr-1 per 1 mg C m-2 d-1 over all uplands
R2 = pd.DataFrame([
 dict(quantity='Upland area (million km2)', value=area.sum() / 1e12),
 dict(quantity='Area inside AOA (share)', value=area[inside].sum() / area.sum()),
 dict(quantity='Area with mapped wet cover within 1 km (share)', value=area[wet].sum() / area.sum()),
 dict(quantity='Area where roots reach the water table (share)', value=area[reach].sum() / area.sum()),
 dict(quantity='Tg CH4 yr-1 per 1 mg C m-2 d-1 uniform departure', value=per_unit),
 dict(quantity='Uniform departure that cancels the soil sink (mg C m-2 d-1)', value=-St.sum() / per_unit),
 dict(quantity='Median measured departure, all 71 sites', value=S.departure.median()),
 dict(quantity='Median measured departure, weak-sink sites', value=S[S.cls == 'weak sink'].departure.median()),
 dict(quantity='Median measured departure, weak-source sites', value=S[S.cls == 'weak source'].departure.median()),
 dict(quantity='Median measured departure, sites with no mapped wet cover', value=S[S.wet_land_1km == 0].departure.median()),
 dict(quantity='Sites with no mapped wet cover (n)', value=(S.wet_land_1km == 0).sum()),
])
R.to_csv(f'{OUT}/thought_experiment_scenarios.csv', index=False); R2.to_csv(f'{OUT}/thought_experiment_scales.csv', index=False)
print(R.round(1).to_string(index=False)); print(R2.round(3).to_string(index=False))

# uniform departures (Discussion: each median applied to all uplands) and the tropical shares quoted in the Discussion
U = R2[R2.quantity.str.startswith('Median measured departure')].rename(columns={'quantity': 'departure', 'value': 'mgC_m2_d'})
U['Tg_CH4_yr_if_uniform'] = U.mgC_m2_d * per_unit
U.sort_values('mgC_m2_d').to_csv(f'{OUT}/thought_experiment_uniform.csv', index=False)
trop = (np.abs(P.lat) < 23.5).values
T = pd.DataFrame([
 dict(quantity='Tropical share of upland area', value=area[trop].sum() / area.sum()),
 dict(quantity='Tropical share of the offset (wet-area + vegetation terms)', value=(Wt + Vt)[trop].sum() / (Wt + Vt).sum()),
 dict(quantity='Towers in the tropics (n)', value=int((S.lat.abs() < 23.5).sum())),
])
T.to_csv(f'{OUT}/thought_experiment_tropics.csv', index=False); print(U.round(2).to_string(index=False)); print(T.round(3).to_string(index=False))
