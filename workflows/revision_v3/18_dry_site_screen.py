"""
18_dry_site_screen.py -- exploratory screen: does anything we have explain departures at the sites with no wetland or
open water within 1 km? Spearman correlation of departure with every available site variable (soil water, climate,
soil, vegetation, ECOSTRESS patches, NEON soil pits), Holm correction across all of them; group tests for method and
ecosystem type. With n of about 26, only correlations of roughly |rho| >= 0.4 can be detected at p < 0.05.
Env: OUT (site_departures.csv, sites_memo_mapfix.csv, dynamic_wetness_site.csv), MODIS_SITE, ECOSTRESS_SITE, MEGAPIT.
Writes dry_site_screen.csv.
"""
import os, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
OUT = os.environ.get('OUT', 'revision_v3')
S = pd.read_csv(f'{OUT}/site_departures.csv').drop(columns=['MAP'], errors='ignore')
S = S.merge(pd.read_csv(f'{OUT}/sites_memo_mapfix.csv')[['SITE_ID', 'MAP']], on='SITE_ID', how='left')
S = S.merge(pd.read_csv(f'{OUT}/dynamic_wetness_site.csv')[['SITE_ID', 'saturation']].rename(columns={'saturation': 'tower_saturation'}), on='SITE_ID', how='left')
S = S.merge(pd.read_csv(os.environ['MODIS_SITE'])[['SITE_ID', 'NPP_gC']], on='SITE_ID', how='left')
E = pd.read_csv(os.environ['ECOSTRESS_SITE']).drop(columns=['method', 'EcoType', 'cls', 'flux'])
S = S.merge(E, on='SITE_ID', how='left').merge(pd.read_csv(os.environ['MEGAPIT'])[['SITE_ID', 'root_D95_cm', 'sat_top_cm']], on='SITE_ID', how='left')
S['neg_log_wtd'] = -np.log10(S.wtd_m); S['aridity_index'] = np.where(S.MAT > -10, S.MAP / (S.MAT + 10), np.nan)
D = S[S.wet_land_1km == 0].copy()
groups = {'soil water': ['tower_saturation', 'sat_rz', 'sat_deep', 'frac_months_rz_above_fc', 'Fw_mean', 'Fw_max', 'neg_log_wtd', 'reach', 'sat_top_cm'],
          'climate': ['MAT', 'MAP', 'aridity_index'], 'soil': ['vertisol'],
          'vegetation': ['LAI_peak', 'GPP_gC', 'ET_mm', 'NPP_gC', 'root_m', 'root_D95_cm', 'rel_leafon'],
          'ECOSTRESS': ['cool2K', 'cool4K', 'LST_sd', 'LST_iqr', 'ET_mean', 'ET_cv', 'ET_p90_p10']}
rows = []
for g, vs in groups.items():
    for v in vs:
        if v not in D: continue
        ok = D[[v, 'departure']].dropna()
        if len(ok) < 6 or ok[v].nunique() < 3: rows.append(dict(group=g, variable=v, n=len(ok), rho=np.nan, p=np.nan)); continue
        r, p = stats.spearmanr(ok[v], ok.departure); rows.append(dict(group=g, variable=v, n=len(ok), rho=r, p=p))
R = pd.DataFrame(rows); k = R.p.notna(); R.loc[k, 'p_holm'] = multipletests(R.loc[k, 'p'], method='holm')[1]
gf, ec = D[D.method == 'GF'].departure, D[D.method == 'EC'].departure
R.loc[len(R)] = dict(group='design', variable=f'method (EC median {ec.median():.2f}, n {len(ec)}; GF median {gf.median():.2f}, n {len(gf)})', n=len(D), rho=np.nan, p=stats.mannwhitneyu(ec, gf).pvalue, p_holm=np.nan)
eg = [d.departure.values for _, d in D.groupby('EcoType') if len(d) >= 3]
R.loc[len(R)] = dict(group='design', variable='ecosystem type (Kruskal-Wallis)', n=len(D), rho=np.nan, p=stats.kruskal(*eg).pvalue, p_holm=np.nan)
R.to_csv(f'{OUT}/dry_site_screen.csv', index=False)
pd.set_option('display.width', 220); print('dry sites:', len(D)); print(R.sort_values('p').round(3).to_string(index=False))

# ---- within-site months, dry vs wet-cover sites: wetness, temperature and greenness anomalies (site fixed effects)
import statsmodels.formula.api as smf
W = pd.read_csv(f'{OUT}/dynamic_wetness_sitemonth.csv')[['SITE_ID', 'Year', 'month', 'wetness']]
O = pd.read_csv(f'{OUT}/sitemonth_observed.csv').merge(W, on=['SITE_ID', 'Year', 'month'], how='left').dropna(subset=['departure', 'wetness', 'T_anom', 'LAI_rel_anom'])
O['y'] = np.arcsinh(O.departure); O['y_w'] = O.y - O.groupby('SITE_ID').y.transform('mean'); O['wa'] = O.wetness - O.groupby('SITE_ID').wetness.transform('mean')
for c in ['wa', 'T_anom', 'LAI_rel_anom']: O[c + '_z'] = O[c] / O[c].std()
dry = set(D.SITE_ID); out = []
for lab, d in [('sites without wet cover', O[O.SITE_ID.isin(dry)]), ('sites with wet cover', O[~O.SITE_ID.isin(dry)])]:
    m = smf.ols('y_w ~ 0 + wa_z + T_anom_z + LAI_rel_anom_z', d).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(d.SITE_ID)[0]}); ci = m.conf_int()
    for t, nm in [('wa_z', 'wetter than usual'), ('T_anom_z', 'warmer than usual'), ('LAI_rel_anom_z', 'greener than usual')]:
        out.append(dict(sites=lab, term=nm, coef=m.params[t], lo=ci.loc[t, 0], hi=ci.loc[t, 1], p=m.pvalues[t], n_months=len(d), n_sites=d.SITE_ID.nunique()))
M = pd.DataFrame(out); M.to_csv(f'{OUT}/dry_vs_wet_within_site.csv', index=False); print(M.round(3).to_string(index=False))
