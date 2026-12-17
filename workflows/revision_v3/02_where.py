"""02_where.py: where do sites depart from the MeMo soil sink?

Site-level departure (gap-filled site-mean total flux minus MeMo class value) against a wetness gradient
and a vegetation gradient. Spearman correlations with Holm correction (all sites, GF, EC); gradient
indices (mean percentile of their variables); departure by wetness x vegetation terciles; a two-index
model on asinh(departure). Reads site_departures.csv from 01. Writes into OUT.
"""
import os, numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
OUT = os.environ.get('OUT', 'revision_v3')
S = pd.read_csv(f'{OUT}/site_departures.csv', index_col='SITE_ID')
S['neg_wtd'] = -np.log10(S.wtd_m)                                  # shallower water table = wetter
WET = ['wet_land_1km', 'water_1km', 'sat_rz', 'sat_deep', 'frac_months_rz_above_fc', 'Fw_mean', 'Fw_max', 'neg_wtd']
VEG = ['LAI_peak', 'GPP_gC', 'ET_mm', 'root_m', 'reach']
S['wet_index'] = S[WET].rank(pct=True).mean(axis=1, skipna=True)
S['veg_index'] = S[VEG].rank(pct=True).mean(axis=1, skipna=True)

rows = []
for sub, d in [('All', S), ('GF', S[S.method == 'GF']), ('EC', S[S.method == 'EC']),
               ('Weak sites', S[S.cls.str.startswith('weak')])]:
    for v in WET + VEG + ['wet_index', 'veg_index']:
        x = d[[v, 'departure']].dropna()
        r, p = spearmanr(x[v], x.departure)
        rows.append(dict(subset=sub, variable=v, group='wetness' if v in WET + ['wet_index'] else 'vegetation', n=len(x), rho=r, p=p))
R = pd.DataFrame(rows)
R['p_holm'] = R.groupby('subset').p.transform(lambda p: multipletests(p, method='holm')[1])
R.to_csv(f'{OUT}/where_spearman.csv', index=False)

S['wet_t'] = pd.qcut(S.wet_index, 3, labels=['dry', 'mid', 'wet'])
S['veg_t'] = pd.qcut(S.veg_index, 3, labels=['low', 'mid', 'high'])
T = S.groupby(['wet_t', 'veg_t'], observed=False).agg(n=('departure', 'size'), median=('departure', 'median'),
                                                      share_above=('departure', lambda x: (x > 0).mean()))
T.to_csv(f'{OUT}/where_terciles.csv')

S['y'] = np.arcsinh(S.departure)
z = lambda c: (S[c] - S[c].mean()) / S[c].std()
S['wet_z'], S['veg_z'] = z('wet_index'), z('veg_index')
fit = smf.ols('y ~ wet_z + veg_z + C(method)', data=S).fit(cov_type='HC3')
pd.DataFrame({'coef': fit.params, 'se': fit.bse, 'p': fit.pvalues}).to_csv(f'{OUT}/where_model.csv')
S.to_csv(f'{OUT}/site_departures_indexed.csv')

print('sites above MeMo:', int((S.departure > 0).sum()), 'of', len(S), '| median departure', round(S.departure.median(), 2))
print('by class: median departure', S.groupby('cls').departure.median().round(2).to_dict())
print('by ecosystem: share above', S.groupby('EcoType').departure.apply(lambda x: round((x > 0).mean(), 2)).to_dict())
print(R[R.subset.isin(['All', 'Weak sites'])].round(3).to_string(index=False))
print(T.round(2).to_string())
print(fit.summary().tables[1]); print('R2', round(fit.rsquared, 3), 'n', int(fit.nobs))
