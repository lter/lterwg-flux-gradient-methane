"""
07_mechanism.py -- planned test of wetness, vegetation and their interaction, plus an
exploratory look at water in the root zone as a route for plant-mediated CH4.

Indices were defined from mechanism before this script was run (2026-12-16):
  Wetness  W = fraction of wetland and open water within 1 km of the tower (wet_land_1km;
               it already includes open water). Rationale: wet area that can supply CH4 to
               the footprint by production and lateral transport.
  Vegetation V = mean percentile of peak LAI, annual GPP and annual ET. Rationale: plant
               productivity, i.e. substrate supply and transpiration-driven gas transport.
  Interaction W x V. Rationale: productive plants rooted near wet ground can feed and vent
               CH4 more than either alone.
Confirmatory model (site level): rank(departure) ~ W + V + W:V + method, each index as a
percentile centred on 0, HC3 standard errors; Holm correction over the three terms, alpha 0.05.
Sensitivity: the same model on asinh(departure).

Exploratory (not in the Holm family): root-zone water.
  Site level: reach = min(root depth / water-table depth, 1) from the global root-depth and
  water-table maps; departure vs reach, reach x V, and reach at sites with no mapped wet cover.
  Month level: within-site anomalies of root-zone saturation and relative LAI, and their
  interaction, in a mixed model with a random intercept per site (observed site-months only).
Env: OUT (folder with site_departures.csv and sitemonth_observed.csv).
"""
import os, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests
OUT = os.environ.get('OUT', 'revision_v3')
S = pd.read_csv(f'{OUT}/site_departures.csv')
pct = lambda s: s.rank(pct=True) - 0.5
S['W'] = pct(S.wet_land_1km)
S['V'] = S[['LAI_peak', 'GPP_gC', 'ET_mm']].rank(pct=True).mean(axis=1, skipna=False)
S['V'] = pct(S.V)
S['r_dep'] = pct(S.departure); S['y'] = np.arcsinh(S.departure)
d = S.dropna(subset=['W', 'V', 'departure'])
rows = []
for lab, f in [('rank', 'r_dep ~ W * V + C(method)'), ('asinh', 'y ~ W * V + C(method)')]:
    m = smf.ols(f, d).fit(cov_type='HC3'); ci = m.conf_int()
    p_holm = multipletests([m.pvalues[t] for t in ['W', 'V', 'W:V']], method='holm')[1]
    for t, ph in zip(['W', 'V', 'W:V'], p_holm):
        rows.append(dict(scale=lab, term=t, n=int(m.nobs), coef=m.params[t], lo=ci.loc[t, 0], hi=ci.loc[t, 1],
                         p=m.pvalues[t], p_holm=ph, R2=m.rsquared))
PL = pd.DataFrame(rows); PL.to_csv(f'{OUT}/mechanism_planned.csv', index=False)
print('PLANNED TESTS'); print(PL.round(3).to_string(index=False))
# descriptive: wet-cover effect by productivity half
for nm, mk in [('low V', d.V <= 0), ('high V', d.V > 0)]:
    r, p = stats.spearmanr(d[mk].wet_land_1km, d[mk].departure); print(f'{nm}: n {mk.sum()} rho(wet cover, departure) {r:.2f} p {p:.3f}')

# ---------- exploratory: root-zone water ----------
E = []
def sp(lab, x, y):
    ok = x.notna() & y.notna(); r, p = stats.spearmanr(x[ok], y[ok]); E.append(dict(analysis=lab, n=int(ok.sum()), stat='rho', value=r, p=p))
sp('departure vs reach, all sites', S.reach, S.departure)
z = S.wet_land_1km == 0
sp('departure vs reach, no mapped wet cover', S[z].reach, S[z].departure)
sp('departure vs mean root-zone saturation', S.sat_rz, S.departure)
sp('departure vs share of months root zone above field capacity', S.frac_months_rz_above_fc, S.departure)
S['R'] = pct(S.reach); dd = S.dropna(subset=['R', 'V', 'W'])
m = smf.ols('r_dep ~ R * V + W + C(method)', dd).fit(cov_type='HC3')
for t in ['R', 'R:V']: E.append(dict(analysis=f'site model rank(dep) ~ reach*V + W + method: {t}', n=int(m.nobs), stat='coef', value=m.params[t], p=m.pvalues[t]))
O = pd.read_csv(f'{OUT}/sitemonth_observed.csv').dropna(subset=['departure', 'sat_rz_anom', 'LAI_rel_anom', 'T_anom'])
O['y'] = np.arcsinh(O.departure)
for c in ['sat_rz_anom', 'LAI_rel_anom', 'T_anom']: O[c + '_z'] = O[c] / O[c].std()
mm = smf.mixedlm('y ~ sat_rz_anom_z * LAI_rel_anom_z + T_anom_z + C(method)', O, groups=O.SITE_ID).fit(reml=True)
for t in ['sat_rz_anom_z', 'LAI_rel_anom_z', 'sat_rz_anom_z:LAI_rel_anom_z', 'T_anom_z']:
    E.append(dict(analysis=f'month model asinh(dep) ~ satRZ*LAI + T (+site): {t}', n=int(mm.nobs), stat='coef', value=mm.params[t], p=mm.pvalues[t]))
E = pd.DataFrame(E); E.to_csv(f'{OUT}/mechanism_rootzone_exploratory.csv', index=False)
print('\nEXPLORATORY: root-zone water'); print(E.round(3).to_string(index=False))
print('\nreach distribution: n', S.reach.notna().sum(), '| reach >= 0.5:', int((S.reach >= 0.5).sum()), '| reach = 1:', int((S.reach >= 0.999).sum()),
      '| median water-table depth (m):', round(S.wtd_m.median(), 1))
