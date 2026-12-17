"""03_when.py: when within the year do sites depart from the MeMo soil sink?

Observed site-months only (sitemonth_observed.csv from 01). Departure = observed monthly total flux - MeMo.
  - share of observed months above MeMo, per site and by calendar month
  - seasonal pattern of site-centred departure (northern-hemisphere sites only for calendar months)
  - leaf-on vs leaf-off and frozen vs thawed months, paired within sites (Wilcoxon)
  - linear mixed model of asinh(departure): site means (between-site, "where") and within-site anomalies
    ("when") of wetness, leaf area and temperature, random intercept per site; all sites, GF, EC
  - per-site within-site Spearman of departure vs root-zone saturation (sites with >= 12 months)
"""
import os, numpy as np, pandas as pd, warnings
from scipy.stats import wilcoxon, spearmanr
import statsmodels.formula.api as smf
warnings.filterwarnings('ignore')
OUT = os.environ.get('OUT', 'revision_v3')
O = pd.read_csv(f'{OUT}/sitemonth_observed.csv')
O['above'] = O.departure > 0
O['dep_c'] = O.departure - O.groupby('SITE_ID').departure.transform('mean')

site = O.groupby('SITE_ID').agg(method=('method', 'first'), cls=('cls', 'first'), months=('above', 'size'),
                                share_above=('above', 'mean'), dep_median=('departure', 'median'))
site.to_csv(f'{OUT}/when_site_share_above.csv')
assert (pd.read_csv(f'{OUT}/site_departures.csv').lat > 0).all(), 'calendar-month summaries assume Northern Hemisphere towers'
mon = O.groupby(['method', 'month']).agg(n=('above', 'size'), share_above=('above', 'mean'),
                                         dep_c_median=('dep_c', 'median'), dep_median=('departure', 'median')).reset_index()
mon.to_csv(f'{OUT}/when_by_month.csv', index=False)

def paired(flag):
    p = O.groupby(['SITE_ID', flag]).departure.mean().unstack().dropna()
    d = p[True] - p[False]
    return dict(contrast=flag, sites=len(d), median_diff=d.median(), share_higher=(d > 0).mean(),
                p_wilcoxon=wilcoxon(d).pvalue if len(d) >= 6 else np.nan)
pc = pd.DataFrame([paired('leaf_on'), paired('frozen')])
pc.to_csv(f'{OUT}/when_paired_contrasts.csv', index=False)

O['y'] = np.arcsinh(O.departure)
B = ['sat_rz_site', 'LAI_rel_site', 'T_site', 'wet_land_1km', 'reach']
Wn = ['sat_rz_anom', 'Fw_m_anom', 'LAI_rel_anom', 'T_anom']
d0 = O.dropna(subset=B + Wn + ['y']).copy()
for c in B + Wn:
    d0[c + '_z'] = (d0[c] - d0[c].mean()) / d0[c].std()
form = 'y ~ ' + ' + '.join(c + '_z' for c in B + Wn)
coefs = []
for sub, d in [('All', d0), ('GF', d0[d0.method == 'GF']), ('EC', d0[d0.method == 'EC'])]:
    f = form + (' + C(method)' if sub == 'All' else '')
    fit = smf.mixedlm(f, d, groups=d.SITE_ID).fit(reml=True)
    ci = fit.conf_int()
    for k in fit.params.index:
        if k == 'Group Var': continue
        coefs.append(dict(subset=sub, term=k, coef=fit.params[k], lo=ci.loc[k, 0], hi=ci.loc[k, 1], p=fit.pvalues[k],
                          scale='between' if any(k.startswith(b) for b in B) else ('within' if any(k.startswith(w) for w in Wn) else '')))
    vc = fit.cov_re.iloc[0, 0]; resid = fit.scale
    coefs.append(dict(subset=sub, term='ICC_site', coef=vc / (vc + resid), scale='', lo=np.nan, hi=np.nan, p=np.nan))
    coefs.append(dict(subset=sub, term='n_obs', coef=len(d), scale='', lo=np.nan, hi=np.nan, p=np.nan))
    coefs.append(dict(subset=sub, term='n_sites', coef=d.SITE_ID.nunique(), scale='', lo=np.nan, hi=np.nan, p=np.nan))
C = pd.DataFrame(coefs); C.to_csv(f'{OUT}/when_mixed_model.csv', index=False)

ws = []
for s, d in O.groupby('SITE_ID'):
    d = d.dropna(subset=['sat_rz'])
    if len(d) >= 12:
        ws.append(dict(SITE_ID=s, method=d.method.iloc[0], n=len(d), rho_sat=spearmanr(d.sat_rz, d.departure)[0],
                       rho_T=spearmanr(d['T'], d.departure)[0], rho_LAI=spearmanr(d.LAI_rel, d.departure, nan_policy='omit')[0]))
WS = pd.DataFrame(ws); WS.to_csv(f'{OUT}/when_within_site_rho.csv', index=False)

print('observed site-months', len(O), 'sites', O.SITE_ID.nunique(), '| share of months above MeMo: overall', round(O.above.mean(), 3))
print('per-site share above MeMo: median', round(site.share_above.median(), 2), '| sites above in every month:', int((site.share_above == 1).sum()),
      '| sites above in <50% of months:', int((site.share_above < .5).sum()))
print(site.groupby('cls').share_above.median().round(2).to_dict())
print(mon.pivot(index='month', columns='method', values='share_above').round(2).T.to_string())
print(mon.pivot(index='month', columns='method', values='dep_c_median').round(2).T.to_string())
print(pc.round(3).to_string(index=False))
print(C[C.subset == 'All'].round(3).to_string(index=False))
print(C[C.term.isin(['ICC_site'])].round(3).to_string(index=False))
print('within-site rho (median, share>0):', {c: (round(WS[c].median(), 2), round((WS[c] > 0).mean(), 2)) for c in ['rho_sat', 'rho_T', 'rho_LAI']}, 'sites', len(WS))
