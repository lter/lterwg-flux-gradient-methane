"""
12_weighted_hierarchical.py -- the planned site test (wetness, vegetation, wetness x vegetation; 07_mechanism.py)
refitted two ways that use the data more efficiently, as sensitivity analyses:
  (a) precision weighting: each site's outcome is the mean of asinh(departure) over its observed site-months, with
      standard error SD/sqrt(n months). Fitted as a random-effects meta-regression: weights 1/(SE^2 + tau^2), tau^2 the
      residual between-site variance (estimated by REML), so precise sites count more without letting a few dominate.
      Also plain inverse-variance weights 1/SE^2 for comparison.
  (b) partial pooling: a mixed model of every observed site-month, asinh(departure) ~ W * V + method, with a random
      intercept per site and ecosystem type as a fixed effect, so sites with many months count more and site means are
      shrunk toward the model.
W and V are the same centred percentiles as in 07 (wet cover within 1 km; mean percentile of peak LAI, GPP and ET).
Holm correction over the three terms in each model. Env: OUT. Writes weighted_hierarchical_tests.csv.
"""
import os, numpy as np, pandas as pd, statsmodels.formula.api as smf, statsmodels.api as sm
from scipy import optimize, stats
from statsmodels.stats.multitest import multipletests
OUT = os.environ.get('OUT', 'revision_v3')
S = pd.read_csv(f'{OUT}/site_departures.csv')
pct = lambda s: s.rank(pct=True) - 0.5
S['W'] = pct(S.wet_land_1km); S['V'] = pct(S[['LAI_peak', 'GPP_gC', 'ET_mm']].rank(pct=True).mean(axis=1, skipna=False))
O = pd.read_csv(f'{OUT}/sitemonth_observed.csv')[['SITE_ID', 'departure']].dropna()
O['y'] = np.arcsinh(O.departure)
g = O.groupby('SITE_ID').y.agg(['mean', 'std', 'size']).rename(columns={'mean': 'ybar', 'size': 'n_months'})
g['se'] = g['std'] / np.sqrt(g.n_months)
D = S.merge(g.reset_index(), on='SITE_ID').dropna(subset=['W', 'V', 'ybar', 'se'])
D['GF'] = (D.method == 'GF').astype(float)
X = np.column_stack([np.ones(len(D)), D.W, D.V, D.W * D.V, D.GF]); y = D.ybar.values; v = D.se.values ** 2
names = ['Intercept', 'wetness', 'vegetation', 'wetness x vegetation', 'GF method']
def fit_w(w):
    W_ = np.diag(w); XtWX = X.T @ W_ @ X; b = np.linalg.solve(XtWX, X.T @ W_ @ y); cov = np.linalg.inv(XtWX); return b, cov
def neg_reml(t2):
    w = 1 / (v + t2); b, cov = fit_w(w); r = y - X @ b
    return 0.5 * (np.sum(np.log(v + t2)) + np.log(np.linalg.det(np.linalg.inv(cov))) + np.sum(w * r ** 2))
t2 = optimize.minimize_scalar(neg_reml, bounds=(0, 50), method='bounded').x
rows = []
def add(model, b, cov, n, extra=''):
    se = np.sqrt(np.diag(cov)); z = b / se; p = 2 * stats.norm.sf(abs(z))
    ph = multipletests(p[1:4], method='holm')[1]
    for k in range(1, 4):
        rows.append(dict(model=model, term=names[k], n_sites=n, coef=b[k], lo=b[k] - 1.96 * se[k], hi=b[k] + 1.96 * se[k], z=z[k], p=p[k], p_holm=ph[k - 1], note=extra))
b, cov = fit_w(1 / (v + t2)); add('random-effects meta-regression (weights 1/(SE^2+tau^2))', b, cov, len(D), f'tau^2 = {t2:.3f}')
b, cov = fit_w(1 / v)
r = y - X @ b; phi = np.sum(r ** 2 / v) / (len(D) - X.shape[1])          # scale for overdispersion
add('inverse-variance weights 1/SE^2 (overdispersion-scaled)', b, cov * max(phi, 1), len(D), f'scale = {phi:.1f}')
b = np.linalg.lstsq(X, y, rcond=None)[0]; m = sm.OLS(y, X).fit(cov_type='HC3'); add('unweighted, same outcome (reference)', m.params, m.cov_params(), len(D))
M = pd.read_csv(f'{OUT}/sitemonth_observed.csv')[['SITE_ID', 'departure', 'EcoType']].dropna().merge(S[['SITE_ID', 'W', 'V', 'method']], on='SITE_ID').dropna(subset=['W', 'V'])
M['y'] = np.arcsinh(M.departure)
mm = smf.mixedlm('y ~ W * V + C(method) + C(EcoType)', M, groups=M.SITE_ID).fit(reml=True)   # random intercept per site; ecosystem type as a fixed effect (3 groups are too few for a variance component)
bb = np.array([mm.params['Intercept'], mm.params['W'], mm.params['V'], mm.params['W:V'], mm.params.get('C(method)[T.GF]', np.nan)])
cv = mm.cov_params().loc[['Intercept', 'W', 'V', 'W:V', 'C(method)[T.GF]'], ['Intercept', 'W', 'V', 'W:V', 'C(method)[T.GF]']].values
add('mixed model of site-months (random intercept per site, ecosystem fixed)', bb, cv, M.SITE_ID.nunique(), f'{len(M)} site-months')
T = pd.DataFrame(rows); T.to_csv(f'{OUT}/weighted_hierarchical_tests.csv', index=False)
print(T.round(3).to_string(index=False))
print('\nsites:', len(D), '| months per site median', int(D.n_months.median()), '| SE of site mean (asinh) median', round(D.se.median(), 3), 'range', round(D.se.min(), 3), '-', round(D.se.max(), 3))
P = pd.read_csv(f'{OUT}/mechanism_planned.csv'); print('\nplanned (unweighted rank) for reference:'); print(P[P.scale == 'rank'][['term', 'coef', 'p', 'p_holm']].round(3).to_string(index=False))
