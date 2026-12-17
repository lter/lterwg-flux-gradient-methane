"""01_departure_tables.py: departures of tower CH4 flux from the MeMo soil sink.

Outputs (in OUT):
  site_departures.csv     one row per upland site (71): gap-filled site-mean total flux (as in the
                          manuscript), MeMo class value, departure, and site wetness / vegetation attributes.
  sitemonth_observed.csv  one row per site-month with enough OBSERVED half-hours (no gap-filled values):
                          observed total flux (turbulent + storage), departure from MeMo, monthly wetness,
                          leaf area and temperature, and their within-site anomalies.
Units: mg C m-2 d-1 (per-30-min rates x 48).
Paths are set in CFG below (to be moved to a config file in the reproducibility step).
"""
import os, numpy as np, pandas as pd
CFG = dict(
    monthly   = os.environ['MONTHLY_PKL'],          # total-flux site-month table (enh_memo/monthly.pkl, Nov-20 snapshot)
    sites     = os.environ['SITES_MEMO'],           # memo/sites_memo.csv (snapshot)
    matrix    = os.environ['MATRIX_SITE'],          # soilsink_matrix/matrix_site_data_total.csv
    gf30      = os.environ['GF_30MIN'],             # diel_seasonal/storage_check/gf_components.csv.gz (observed GF half-hours)
    ec_dir    = os.environ['EC_DIR'],               # snapshot ec/ folder: <SITE>.csv.gz with observed total flux
    out       = os.environ.get('OUT', 'revision_v3'),
    min_hh=30, min_days=3)
os.makedirs(CFG['out'], exist_ok=True)

m = pd.read_pickle(CFG['monthly'])
up = sorted(m.SITE_ID.unique())                                   # the 71 upland sites
sm = pd.read_csv(CFG['sites']).set_index('SITE_ID').loc[up]
mx = pd.read_csv(CFG['matrix']).set_index('SITE_ID').loc[up]

# ---------- site table ----------
first = m.groupby('SITE_ID').first()
mean = m.groupby('SITE_ID')[['sat_rz', 'sat_deep', 'Fw_m', 'LAI_m', 'GPP_gC', 'T']].mean()
S = pd.DataFrame({
    'method': sm.method, 'EcoType': sm.EcoType, 'cls': sm.cls,
    'flux': sm.flux, 'memo': sm.soil_sink_MeMo2, 'memo_class': sm.memo_class2,
    'departure': sm.flux - sm.soil_sink_MeMo2,
    # wetness gradient
    'wet_land_1km': first.wet_land, 'herb_wetland_1km': mx.herb_wetland_1000m, 'water_1km': mx.water_1000m,
    'sat_rz': mean.sat_rz, 'sat_deep': mean.sat_deep, 'frac_months_rz_above_fc': mx.frac_months_rz_above_fc,
    'Fw_mean': mx.Fw_mean, 'Fw_max': mx.Fw_max, 'wtd_m': first.wtd_m,
    # vegetation gradient
    'LAI_peak': mx.LAI_peak, 'GPP_gC': mx.GPP_gC, 'ET_mm': mx.ET_mm, 'root_m': first.root_m, 'reach': first.reach,
    # context
    'MAT': sm.MAT, 'MAP': sm.MAP, 'lat': sm.lat, 'lon': sm.lon, 'group': first.group,
    'rel_day_excess': mx.rel_day_excess, 'rel_leafon': mx.rel_leafon, 'vertisol': first.vertisol})
S.index.name = 'SITE_ID'
S.to_csv(f"{CFG['out']}/site_departures.csv")

# ---------- observed site-month table ----------
def monthly_observed(d, site_col, time_col, flux_col):
    d = d[[site_col, time_col, flux_col]].dropna().rename(columns={site_col: 'SITE_ID', time_col: 't', flux_col: 'f'})
    d['t'] = pd.to_datetime(d.t, format='mixed')
    d['Year'], d['month'], d['day'] = d.t.dt.year, d.t.dt.month, d.t.dt.floor('D')
    d['block'] = d.t.dt.hour // 6                                  # four 6-h blocks (local time)
    g = d.groupby(['SITE_ID', 'Year', 'month'])
    o = g.agg(n_hh=('f', 'size'), n_days=('day', 'nunique'), n_blocks=('block', 'nunique'), flux_raw=('f', 'mean'))
    bal = d.groupby(['SITE_ID', 'Year', 'month', 'block']).f.mean().groupby(['SITE_ID', 'Year', 'month']).mean()
    o['flux_bal'] = bal
    o[['flux_raw', 'flux_bal']] *= 48                              # per-30-min rate -> mg C m-2 d-1
    return o.reset_index()

gf = pd.read_csv(CFG['gf30'])
gf = gf[gf.SITE_ID.isin(up)]
og = monthly_observed(gf, 'SITE_ID', 'lst', 'CH4_total_mgC_30min').assign(method='GF')
ec_sites = [s for s in up if os.path.exists(f"{CFG['ec_dir']}/{s}.csv.gz")]
ec = pd.concat([pd.read_csv(f"{CFG['ec_dir']}/{s}.csv.gz", usecols=['SITE_ID', 'lst', 'FCH4_mgC_30min']) for s in ec_sites])
oe = monthly_observed(ec, 'SITE_ID', 'lst', 'FCH4_mgC_30min').assign(method='EC')
O = pd.concat([og, oe], ignore_index=True)
O = O[(O.n_hh >= CFG['min_hh']) & (O.n_days >= CFG['min_days'])]
O['flux'] = np.where(O.n_blocks == 4, O.flux_bal, O.flux_raw)   # balanced over the day where all blocks sampled

cov = m[['SITE_ID', 'Year', 'month', 'sat_rz', 'sat_deep', 'wet_above_fc_rz', 'Fw_m', 'LAI_m', 'LAI_rel', 'GPP_gC', 'T']]
O = O.merge(cov, on=['SITE_ID', 'Year', 'month'], how='left')
O = O.merge(S[['EcoType', 'cls', 'memo', 'wet_land_1km', 'reach', 'group']], left_on='SITE_ID', right_index=True)
O['departure'] = O.flux - O.memo
O['frozen'] = O['T'] < 0
O['leaf_on'] = O.LAI_rel >= 0.5
for v in ['sat_rz', 'sat_deep', 'Fw_m', 'LAI_rel', 'T']:
    O[v + '_site'] = O.groupby('SITE_ID')[v].transform('mean')
    O[v + '_anom'] = O[v] - O[v + '_site']
O.to_csv(f"{CFG['out']}/sitemonth_observed.csv", index=False)

print('sites', len(S), S.method.value_counts().to_dict())
print('observed site-months', len(O), O.groupby('method').SITE_ID.nunique().to_dict(), O.groupby('method').size().to_dict(),
      '| all 4 day-blocks sampled:', round((O.n_blocks == 4).mean(), 3))
print('site-months by calendar month:', O.groupby('month').size().to_dict())
