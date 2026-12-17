"""
10_greenness_timing.py -- does greenness improve the predicted seasonal timing of departures at towers
that the model has not seen? (Decides whether greenness belongs in a global seasonal-timing layer.)

Within-site anomalies only (each site's months minus its own mean), so the check is about timing, not level.
Models, fitted on all other sites and used to predict the held-out site (leave one site out):
  A: wetness anomaly + temperature anomaly
  B: A + greenness anomaly (relative LAI)
Skill for each held-out site:
  - month-to-month: correlation and squared error between predicted and observed within-site anomalies of asinh(departure)
  - seasonal cycle: correlation of the 12 calendar-month means (sites with at least 8 calendar months),
    and whether the predicted peak month is within one month of the observed peak
Also: greenness coefficient by ecosystem type (site fixed effects, site-clustered errors).
Env: OUT (sitemonth_observed.csv, dynamic_wetness_sitemonth.csv). Writes greenness_timing_by_site.csv, greenness_timing_summary.csv.
"""
import os, numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
OUT = os.environ.get('OUT', 'revision_v3')
W = pd.read_csv(f'{OUT}/dynamic_wetness_sitemonth.csv')[['SITE_ID', 'Year', 'month', 'wetness']]
O = pd.read_csv(f'{OUT}/sitemonth_observed.csv').merge(W, on=['SITE_ID', 'Year', 'month'], how='left')
O = O.dropna(subset=['departure', 'wetness', 'LAI_rel_anom', 'T_anom']).copy()
O['y'] = np.arcsinh(O.departure); O['y_w'] = O.y - O.groupby('SITE_ID').y.transform('mean')
O['wet_anom'] = O.wetness - O.groupby('SITE_ID').wetness.transform('mean')
for c in ['wet_anom', 'LAI_rel_anom', 'T_anom']: O[c + '_z'] = O[c] / O[c].std()
FA = 'y_w ~ 0 + wet_anom_z + T_anom_z'; FB = FA + ' + LAI_rel_anom_z'
rows = []
for s in O.SITE_ID.unique():
    tr, te = O[O.SITE_ID != s], O[O.SITE_ID == s].copy()
    for lab, f in [('A', FA), ('B', FB)]: te['p' + lab] = smf.ols(f, tr).fit().predict(te)
    r = dict(SITE_ID=s, EcoType=te.EcoType.iloc[0], method=te.method.iloc[0], n_months=len(te))
    for lab in ['A', 'B']:
        r['r_month_' + lab] = te.y_w.corr(te['p' + lab]) if te.y_w.std() > 0 else np.nan
        r['sse_' + lab] = ((te.y_w - te['p' + lab]) ** 2).sum()
    cyc = te.groupby('month')[['y_w', 'pA', 'pB']].mean()
    r['n_cal_months'] = len(cyc)
    if len(cyc) >= 8:
        for lab in ['A', 'B']:
            r['r_cycle_' + lab] = cyc.y_w.corr(cyc['p' + lab])
            d = abs(cyc['p' + lab].idxmax() - cyc.y_w.idxmax()); r['peak_within1_' + lab] = int(min(d, 12 - d) <= 1)
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(f'{OUT}/greenness_timing_by_site.csv', index=False)
sst = (O.y_w ** 2).sum(); c = R.dropna(subset=['r_cycle_A'])
Sm = [dict(quantity='sites', value=len(R)), dict(quantity='site-months', value=int(R.n_months.sum())),
      dict(quantity='out-of-site R2, wetness + temperature', value=1 - R.sse_A.sum() / sst),
      dict(quantity='out-of-site R2, + greenness', value=1 - R.sse_B.sum() / sst),
      dict(quantity='median site month-to-month r, A', value=R.r_month_A.median()), dict(quantity='median site month-to-month r, B', value=R.r_month_B.median()),
      dict(quantity='share of sites where greenness lowers squared error', value=(R.sse_B < R.sse_A).mean()),
      dict(quantity='Wilcoxon p, squared error B vs A', value=stats.wilcoxon(R.sse_B, R.sse_A).pvalue),
      dict(quantity='sites with >= 8 calendar months', value=len(c)),
      dict(quantity='median seasonal-cycle r, A', value=c.r_cycle_A.median()), dict(quantity='median seasonal-cycle r, B', value=c.r_cycle_B.median()),
      dict(quantity='share of sites where greenness raises seasonal-cycle r', value=(c.r_cycle_B > c.r_cycle_A).mean()),
      dict(quantity='Wilcoxon p, seasonal-cycle r B vs A', value=stats.wilcoxon(c.r_cycle_B, c.r_cycle_A).pvalue),
      dict(quantity='peak month within 1 month, A (share)', value=c.peak_within1_A.mean()), dict(quantity='peak month within 1 month, B (share)', value=c.peak_within1_B.mean())]
for e in ['Forest', 'Grassland', 'Shrubland']:
    d = O[O.EcoType == e]
    m = smf.ols(FB, d).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(d.SITE_ID)[0]}); ci = m.conf_int()
    Sm += [dict(quantity=f'greenness coefficient, {e} (n sites {d.SITE_ID.nunique()})', value=m.params['LAI_rel_anom_z']),
           dict(quantity=f'  95% CI low, {e}', value=ci.loc['LAI_rel_anom_z', 0]), dict(quantity=f'  95% CI high, {e}', value=ci.loc['LAI_rel_anom_z', 1])]
    rr = R[R.EcoType == e]; Sm.append(dict(quantity=f'  share of {e} sites where greenness lowers squared error', value=(rr.sse_B < rr.sse_A).mean()))
Sm = pd.DataFrame(Sm); Sm.to_csv(f'{OUT}/greenness_timing_summary.csv', index=False)
print(Sm.round(3).to_string(index=False))
