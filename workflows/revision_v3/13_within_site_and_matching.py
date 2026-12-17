"""
13_within_site_and_matching.py -- tests that compare towers with themselves, or with matched sites, so that the large
differences between sites drop out (plan approved 2026-12-16).
  1. Wetter vs drier years at the same tower: site-years with >= 6 observed months; annual mean asinh(departure)
     on annual mean wetness index and temperature anomaly, site fixed effects (site-demeaned), site-clustered errors.
  2. Rain pulses: events = days in a site's top 5% of daily precipitation after 5 dry days (< 1 mm); flux in days
     +1..+10 minus days -5..-1 (>= 3 observed days in each window), tested across events with site-clustered errors.
     Eddy-covariance towers: days with >= 50% of half-hours measured. Gradient-flux towers: days with >= 8 measured
     half-hours (gradient fluxes are too sparse for the 24-half-hour rule in the plan; only 12 sites had such days).
     Daily ERA5-Land precipitation in the half-hourly tables repeats hourly values, so daily sums are halved for
     half-hourly records.
  4. Scaling: among sites with wet cover, Spearman of departure with the wet-cover fraction.
  5. Influence: the planned wetness test (07) refitted leaving out one site and one ecosystem type at a time;
     bootstrap 95% intervals (2,000 resamples of sites) for the class medians of the global figure.
Env: OUT, SBX_EC (folder with ec_daily_observed.csv.gz), GF_30MIN, NEON_ERA5 (NEON_ERA5_gapfilled_30min.csv.gz).
"""
import os, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests
OUT = os.environ.get('OUT', 'revision_v3'); rows = []
S = pd.read_csv(f'{OUT}/site_departures.csv'); memo = S.set_index('SITE_ID').memo
# ---- 1. years
W = pd.read_csv(f'{OUT}/dynamic_wetness_sitemonth.csv')[['SITE_ID', 'Year', 'month', 'wetness']]
O = pd.read_csv(f'{OUT}/sitemonth_observed.csv').merge(W, on=['SITE_ID', 'Year', 'month'], how='left').dropna(subset=['departure', 'wetness', 'T_anom'])
O['y'] = np.arcsinh(O.departure)
Y = O.groupby(['SITE_ID', 'Year']).agg(y=('y', 'mean'), wet=('wetness', 'mean'), T=('T_anom', 'mean'), n=('y', 'size')).reset_index()
Y = Y[Y.n >= 6]; Y = Y[Y.groupby('SITE_ID').Year.transform('size') >= 2].copy()
for c in ['y', 'wet', 'T']: Y[c + '_w'] = Y[c] - Y.groupby('SITE_ID')[c].transform('mean')
Y['wet_z'] = Y.wet_w / Y.wet_w.std(); Y['T_z'] = Y.T_w / Y.T_w.std()
m = smf.ols('y_w ~ 0 + wet_z + T_z', Y).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(Y.SITE_ID)[0]}); ci = m.conf_int()
for t, lab in [('wet_z', 'wetter year (per SD of between-year wetness)'), ('T_z', 'warmer year (per SD)')]:
    rows.append(dict(test='1 years', term=lab, n=len(Y), n_sites=Y.SITE_ID.nunique(), effect=m.params[t], lo=ci.loc[t, 0], hi=ci.loc[t, 1], p=m.pvalues[t]))
# ---- 2. rain pulses
def events(d, label):
    out = []
    for s, g in d.groupby('SITE_ID'):
        g = g.set_index('day').asfreq('D'); P = g.P
        thr = P.quantile(0.95); dry5 = (P.shift(1) < 1).rolling(5).sum() == 5
        for t in g.index[(P >= thr) & (P >= 1) & dry5.fillna(False)]:
            pre = g.flux.loc[t - pd.Timedelta(days=5): t - pd.Timedelta(days=1)]; post = g.flux.loc[t + pd.Timedelta(days=1): t + pd.Timedelta(days=10)]
            if pre.notna().sum() >= 3 and post.notna().sum() >= 3:
                out.append(dict(SITE_ID=s, day=t, diff=post.mean() - pre.mean(), pre=pre.mean(), post=post.mean(), net=label))
    return pd.DataFrame(out)
ec = pd.read_csv(os.path.join(os.environ['SBX_EC'], 'ec_daily_observed.csv.gz'), usecols=['SITE_ID', 'day', 'frac_obs', 'flux', 'precip', 'step_per_day'])
ec['day'] = pd.to_datetime(ec.day); ec['P'] = np.where(ec.step_per_day == 48, ec.precip / 2, ec.precip)
ec['flux'] = np.where(ec.frac_obs >= 0.5, ec.flux * 48, np.nan)  # flux is a per-30-min rate at every site (also hourly ones) -> mg C m-2 d-1
gfc = pd.read_csv(os.environ['GF_30MIN'], usecols=['SITE_ID', 'lst', 'CH4_total_mgC_30min']).dropna()
gfc['day'] = pd.to_datetime(gfc.lst, format='mixed').dt.floor('D')
gd = gfc.groupby(['SITE_ID', 'day']).CH4_total_mgC_30min.agg(['mean', 'size']).reset_index(); gd['flux'] = np.where(gd['size'] >= 8, gd['mean'] * 48, np.nan)
npre = pd.read_csv(os.environ['NEON_ERA5'], usecols=['SITE_ID', 'Date', 'ERA5_precip_mm']); npre['day'] = pd.to_datetime(npre.Date).dt.floor('D')
nd = (npre.groupby(['SITE_ID', 'day']).ERA5_precip_mm.sum() / 2).rename('P').reset_index()
gd = nd.merge(gd[['SITE_ID', 'day', 'flux']], on=['SITE_ID', 'day'], how='left')
E = pd.concat([events(ec[['SITE_ID', 'day', 'P', 'flux']], 'EC'), events(gd, 'GF')], ignore_index=True)
E.to_csv(f'{OUT}/rain_pulse_events.csv', index=False)
for lab, d in [('eddy-covariance towers', E[E.net == 'EC']), ('gradient-flux towers', E[E.net == 'GF']), ('all towers', E)]:
    if len(d) < 5 or d.SITE_ID.nunique() < 3: continue
    m = smf.ols('diff ~ 1', d).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(d.SITE_ID)[0]}); ci = m.conf_int()
    rows.append(dict(test='2 rain pulses', term=f'flux after minus before rain, {lab} (mg C m-2 d-1)', n=len(d), n_sites=d.SITE_ID.nunique(),
                     effect=m.params['Intercept'], lo=ci.loc['Intercept', 0], hi=ci.loc['Intercept', 1], p=m.pvalues['Intercept']))
    rows.append(dict(test='2 rain pulses', term=f'median of site-mean differences, {lab}', n=d.SITE_ID.nunique(), n_sites=d.SITE_ID.nunique(),
                     effect=d.groupby('SITE_ID')['diff'].mean().median(), lo=np.nan, hi=np.nan, p=stats.wilcoxon(d.groupby('SITE_ID')['diff'].mean()).pvalue))
# ---- 4. scaling
w = S[S.wet_land_1km > 0]; r, p = stats.spearmanr(w.wet_land_1km, w.departure)
rows.append(dict(test='4 scaling', term='departure vs wet-cover fraction, sites with wet cover (Spearman rho)', n=len(w), n_sites=len(w), effect=r, lo=np.nan, hi=np.nan, p=p))
# ---- 5. influence
pct = lambda s: s.rank(pct=True) - 0.5
def planned(d):
    d = d.copy(); d['W'] = pct(d.wet_land_1km); d['V'] = pct(d[['LAI_peak', 'GPP_gC', 'ET_mm']].rank(pct=True).mean(axis=1, skipna=False)); d['r'] = pct(d.departure)
    d = d.dropna(subset=['W', 'V']); m = smf.ols('r ~ W * V + C(method)', d).fit(cov_type='HC3')
    return m.params['W'], multipletests([m.pvalues[t] for t in ['W', 'V', 'W:V']], method='holm')[1][0]
loo = pd.DataFrame([dict(left_out=s, coef=planned(S[S.SITE_ID != s])[0], p_holm=planned(S[S.SITE_ID != s])[1]) for s in S.SITE_ID])
rows.append(dict(test='5 influence', term='wetness coefficient, leave one site out (min)', n=len(loo), n_sites=70, effect=loo.coef.min(), lo=np.nan, hi=np.nan, p=loo.p_holm.max()))
rows.append(dict(test='5 influence', term='wetness coefficient, leave one site out (max)', n=len(loo), n_sites=70, effect=loo.coef.max(), lo=np.nan, hi=np.nan, p=loo.p_holm.min()))
for e in ['Forest', 'Grassland', 'Shrubland']:
    c, ph = planned(S[S.EcoType != e]); rows.append(dict(test='5 influence', term=f'wetness coefficient without {e} sites', n=int((S.EcoType != e).sum()), n_sites=int((S.EcoType != e).sum()), effect=c, lo=np.nan, hi=np.nan, p=ph))
rng = np.random.default_rng(11)
for lab, d in [('wet cover', S[S.wet_land_1km > 0].departure.values), ('no wet cover', S[S.wet_land_1km == 0].departure.values)]:
    b = [np.median(rng.choice(d, len(d))) for _ in range(2000)]
    rows.append(dict(test='5 influence', term=f'median departure, {lab} (bootstrap 95% CI)', n=len(d), n_sites=len(d), effect=np.median(d), lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5), p=np.nan))
R = pd.DataFrame(rows); R.to_csv(f'{OUT}/within_site_and_matching_tests.csv', index=False); loo.to_csv(f'{OUT}/leave_one_site_out.csv', index=False)
pd.set_option('display.width', 250); print(R.round(3).to_string(index=False))
