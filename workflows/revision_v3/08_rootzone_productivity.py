"""
08_rootzone_productivity.py -- exploratory: does productivity (LAI, GPP, NPP) matter for the departure
from the MeMo soil sink when water reaches the root zone? Plus a check with tower-pixel NPP that decides
whether global GPP is worth fetching for the map.

Water in the root zone, three ways (all fixed before running, 2026-12-16):
  site, map-based : root_reach_frac = rooting depth / water-table depth, capped at 1 (global maps)
                    'roots reach water table' = top third of sites by root_reach_frac
  site, soil water: share of months with ERA5-Land root-zone moisture above field capacity
                    'root zone often wet' = above the median site
  month           : root zone above field capacity in that month (ERA5-Land)
Productivity: peak LAI, MODIS annual GPP and MODIS annual NPP at the tower pixel (site level);
              relative LAI anomaly within each site (month level).
Decision rule for fetching global GPP (fixed before running): fetch only if, in the site model
  rank(departure) ~ wet cover * NPP + method, the NPP term or the wet cover x NPP term has p < 0.05.
Env: OUT (site_departures.csv, sitemonth_observed.csv); MODIS_SITE (site_modis_annual.csv with NPP_gC).
Writes: rootzone_productivity_site.csv, rootzone_productivity_month.csv, npp_check.csv
"""
import os, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
OUT = os.environ.get('OUT', 'revision_v3')
S = pd.read_csv(f'{OUT}/site_departures.csv').rename(columns={'reach': 'root_reach_frac', 'wet_land_1km': 'wet_cover_1km'})
npp = pd.read_csv(os.environ['MODIS_SITE'])[['SITE_ID', 'NPP_gC']].rename(columns={'NPP_gC': 'NPP_modis'})
S = S.merge(npp, on='SITE_ID', how='left').rename(columns={'GPP_gC': 'GPP_modis'})
pct = lambda s: s.rank(pct=True) - 0.5
S['r_dep'] = pct(S.departure)
S['roots_reach_wt'] = np.where(S.root_reach_frac >= S.root_reach_frac.quantile(2 / 3), 'roots reach water table (top third)', 'rest')
S.loc[S.root_reach_frac.isna(), 'roots_reach_wt'] = np.nan
S['rz_often_wet'] = np.where(S.frac_months_rz_above_fc > S.frac_months_rz_above_fc.median(), 'root zone often wet', 'root zone rarely wet')
print('sites with NPP:', S.NPP_modis.notna().sum(), '| rho(GPP, NPP) =', round(stats.spearmanr(S.GPP_modis, S.NPP_modis, nan_policy='omit')[0], 2))
rows = []
for split in ['roots_reach_wt', 'rz_often_wet']:
    for grp, d in S.dropna(subset=[split]).groupby(split):
        for pv in ['LAI_peak', 'GPP_modis', 'NPP_modis']:
            ok = d[[pv, 'departure']].dropna(); r, p = stats.spearmanr(ok[pv], ok.departure)
            rows.append(dict(split=split, group=grp, productivity=pv, n=len(ok), rho=r, p=p))
    for pv in ['LAI_peak', 'GPP_modis', 'NPP_modis']:
        d = S.dropna(subset=[split, pv]).copy(); d['P'] = pct(d[pv]); d['Wc'] = pct(d.wet_cover_1km)
        d['Z'] = (d[split] == d[split].unique()[0]).astype(int) if split == 'rz_often_wet' else (d[split] != 'rest').astype(int)
        if split == 'rz_often_wet': d['Z'] = (d[split] == 'root zone often wet').astype(int)
        m = smf.ols('r_dep ~ P * Z + Wc + C(method)', d).fit(cov_type='HC3')
        rows.append(dict(split=split, group='interaction: productivity x water in root zone (controls wet cover, method)',
                         productivity=pv, n=int(m.nobs), rho=m.params['P:Z'], p=m.pvalues['P:Z']))
R = pd.DataFrame(rows); R.to_csv(f'{OUT}/rootzone_productivity_site.csv', index=False)
print('\nSITE LEVEL (rho = Spearman of productivity with departure; interaction rows give the coefficient)')
print(R.round(3).to_string(index=False))

O = pd.read_csv(f'{OUT}/sitemonth_observed.csv').dropna(subset=['departure', 'LAI_rel_anom', 'T_anom', 'wet_above_fc_rz'])
O['y'] = np.arcsinh(O.departure)
O['rz_wet_month'] = (O.wet_above_fc_rz > 0).astype(int)
O['LAI_anom_z'] = O.LAI_rel_anom / O.LAI_rel_anom.std(); O['T_anom_z'] = O.T_anom / O.T_anom.std()
print('\nshare of site-months with root zone above field capacity:', round(O.rz_wet_month.mean(), 3), '| n', len(O))
mm = smf.mixedlm('y ~ LAI_anom_z * rz_wet_month + T_anom_z + C(method)', O, groups=O.SITE_ID).fit(reml=True)
M = []
for t, lab in [('LAI_anom_z', 'greener than usual, root zone not wet'), ('rz_wet_month', 'root zone wet (vs not)'),
               ('LAI_anom_z:rz_wet_month', 'extra greenness effect when root zone wet'), ('T_anom_z', 'warmer than usual')]:
    M.append(dict(term=lab, coef=mm.params[t], p=mm.pvalues[t], n_months=int(mm.nobs)))
for k, lab in [(0, 'root zone not wet'), (1, 'root zone wet')]:
    d = O[O.rz_wet_month == k]; f = smf.mixedlm('y ~ LAI_anom_z + T_anom_z + C(method)', d, groups=d.SITE_ID).fit(reml=True)
    M.append(dict(term=f'greener than usual, months with {lab} only', coef=f.params['LAI_anom_z'], p=f.pvalues['LAI_anom_z'], n_months=int(f.nobs)))
M = pd.DataFrame(M); M.to_csv(f'{OUT}/rootzone_productivity_month.csv', index=False)
print('\nMONTH LEVEL (asinh departure, within-site anomalies, random intercept per site)'); print(M.round(3).to_string(index=False))

d = S.dropna(subset=['NPP_modis']).copy(); d['P'] = pct(d.NPP_modis); d['Wc'] = pct(d.wet_cover_1km)
m = smf.ols('r_dep ~ Wc * P + C(method)', d).fit(cov_type='HC3'); ci = m.conf_int()
N = pd.DataFrame([dict(term=t, coef=m.params[k], lo=ci.loc[k, 0], hi=ci.loc[k, 1], p=m.pvalues[k], n=int(m.nobs))
                  for k, t in [('Wc', 'wet cover'), ('P', 'NPP'), ('Wc:P', 'wet cover x NPP')]])
r, p = stats.spearmanr(d.NPP_modis, d.departure)
N.loc[len(N)] = dict(term='Spearman NPP vs departure', coef=r, lo=np.nan, hi=np.nan, p=p, n=len(d))
N.to_csv(f'{OUT}/npp_check.csv', index=False)
print('\nNPP CHECK'); print(N.round(3).to_string(index=False))
fetch = (N.set_index('term').loc[['NPP', 'wet cover x NPP'], 'p'] < 0.05).any()
print('\nDecision rule met (fetch global GPP):', bool(fetch))
