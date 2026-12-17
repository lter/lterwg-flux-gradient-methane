"""
06b_check_remaining_numbers.py -- numbers in the merged Manuscript tab that 06_check_numbers.py does not cover:
Fig. 1 statistics (figures/fig_data.py), class shares, the thought-experiment tropical shares, the productive-half split,
the site-month count of the mixed model, the between-site / sampling variance ratio, and the figure-caption counts.
Prints PASS/FAIL and writes OUT/manuscript_number_check_extra.csv. Env: OUT.
"""
import os, numpy as np, pandas as pd
from scipy.stats import spearmanr
OUT = os.environ.get('OUT', 'revision_v3')
S = pd.read_csv(f'{OUT}/site_departures.csv'); O = pd.read_csv(f'{OUT}/sitemonth_observed.csv')
F1 = pd.read_csv(f'{OUT}/figdata/fig1_numbers.csv').set_index('quantity').value
TR = pd.read_csv(f'{OUT}/thought_experiment_tropics.csv').set_index('quantity').value
SL = pd.read_csv(f'{OUT}/thought_experiment_scales.csv').set_index('quantity').value
WH = pd.read_csv(f'{OUT}/weighted_hierarchical_tests.csv'); TQ = pd.read_csv(f'{OUT}/dynamic_wetness_text_quantities.csv').set_index('quantity').value
S['V'] = S[['LAI_peak', 'GPP_gC', 'ET_mm']].rank(pct=True).mean(axis=1, skipna=False); d = S.dropna(subset=['V'])
hi, lo = d[d.V > d.V.median()], d[d.V <= d.V.median()]
# between-site variance (tau^2 of the random-effects meta-regression) relative to the median sampling variance of a site mean
g = O[['SITE_ID', 'departure']].dropna().assign(y=lambda x: np.arcsinh(x.departure)).groupby('SITE_ID').y.agg(['std', 'size'])
se2 = (g['std'] ** 2 / g['size']).dropna()
tau2 = float(WH.note.dropna().str.extract(r'tau\^2 = ([\d.]+)')[0].dropna().astype(float).iloc[0])
n_sm = int(WH.note.dropna().str.extract(r'(\d+) site-months')[0].dropna().astype(int).iloc[0])
C = [
 ('share of sites, weak source (%)', 100 * F1['share of sites, weak source'], 49, 0.5),
 ('share of sites, weak sink (%)', 100 * F1['share of sites, weak sink'], 13, 0.5),
 ('share of sites, strong source (%)', 100 * F1['share of sites, strong source'], 28, 0.5),
 ('share of sites, strong sink (%)', 100 * F1['share of sites, strong sink'], 10, 0.5),
 ('no site a source on every observed day', F1['sites that were a source on every observed day'], 0, 0),
 ('no site a sink on every observed day', F1['sites that were a sink on every observed day'], 0, 0),
 ('ICC of source-day share', F1['ICC of source-day share across site-years'], 0.85, 0.005),
 ('site-years for the ICC', F1['site-years (>= 30 observed days, sites with >= 2 years)'], 201, 0),
 ('median departure, abstract (1 decimal)', S.departure.median(), 2.7, 0.05),
 ('wet cover vs departure, productive half rho', spearmanr(hi.wet_land_1km, hi.departure)[0], 0.77, 0.005), ('productive half n', len(hi), 33, 0),
 ('wet cover vs departure, less productive half rho', spearmanr(lo.wet_land_1km, lo.departure)[0], 0.29, 0.005), ('less productive half n', len(lo), 34, 0),
 ('site-months in the mixed-model robustness check', n_sm, 2413, 0),
 ('between-site variance / median sampling variance of a site mean', tau2 / se2.median(), 30, 0.5),
 ('Fig. 4a n', len(S), 71, 0), ('Fig. 4a rho', spearmanr(S.wet_land_1km, S.departure)[0], 0.45, 0.005),
 ('Fig. 5 site-months', len(O), 2520, 0), ('Fig. 5 towers', O.SITE_ID.nunique(), 68, 0),
 ('Fig. 5c between-site share (%)', 100 * TQ['between-site share of variance (mixed model)'], 42, 0.5),
 ('upland area with mapped wet cover (%)', 100 * SL['Area with mapped wet cover within 1 km (share)'], 15, 0.5),
 ('tropical share of upland area (%)', 100 * TR['Tropical share of upland area'], 41, 0.5),
 ('tropical share of the offset (%)', 100 * TR['Tropical share of the offset (wet-area + vegetation terms)'], 74, 0.5),
 ('towers in the tropics', TR['Towers in the tropics (n)'], 3, 0),
 ('site-months with tower soil moisture (%)', 100 * TQ['share of modelled site-months with tower soil moisture'], 65, 0.5),
 ('sites using ERA5-Land only', TQ['sites using ERA5-Land only'], 17, 0),
 ('GF sites', (S.method == 'GF').sum(), 42, 0), ('EC towers', (S.method == 'EC').sum(), 29, 0),
]
res = pd.DataFrame(C, columns=['claim', 'computed', 'text', 'tol']); res['ok'] = (res.computed - res.text).abs() <= res.tol + 1e-9
res.to_csv(f'{OUT}/manuscript_number_check_extra.csv', index=False)
pd.set_option('display.width', 200); print(res[~res.ok].to_string(index=False) if (~res.ok).any() else 'no failures')
print(f'{res.ok.sum()} of {len(res)} checks pass')
