"""
09_dynamic_wetness.py -- a time-varying wetness index for each tower, and the site and monthly tests with it.

Index (fixed 2026-12-16, before any test was run with it; no free parameters):
  1. Soil moisture: tower-measured volumetric soil water content, monthly mean of all sensors
     (NEON profile mean; AmeriFlux SWC_* columns averaged, percent -> fraction, months with >= 240 valid half-hours).
  2. Gaps: ERA5-Land soil moisture over the rooting depth (sm_rz), rescaled to each tower's sensors by matching
     mean and standard deviation over months with both (>= 12 months); sites without tower data use ERA5-Land as is.
  3. Saturation: soil moisture / porosity (rz_phi, the same porosity for both sources), clipped to 0-1.
  4. Wet-area amplification: the share of the 1 km area that is wetland or open water (ESA WorldCover) is counted
     as saturated:  wetness = saturation + (1 - saturation) * wet_cover_1km.
Mapped water-table depth is not part of the index.
Tests: site level -- the planned model of 07_mechanism.py with this index in place of wet cover
  (rank(departure) ~ wetness * vegetation + method, Holm over three terms), and wet cover on the same sites for
  comparison. Month level -- mixed model of asinh(departure) with a random intercept per site: site-mean wetness
  (between sites), within-site wetness anomaly, greenness anomaly and their interaction, temperature anomaly, method;
  the interaction is also fitted with site fixed effects and site-clustered errors.
Env: OUT, MONTHLY_PKL (ERA5-Land root-zone columns), NEON_SWC (month_sign_neon_swc.csv), AMF_DIR (AmeriFlux HH files).
"""
import os, glob, gzip, re, numpy as np, pandas as pd, statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
OUT = os.environ.get('OUT', 'revision_v3')
S = pd.read_csv(f'{OUT}/site_departures.csv')
era = pd.read_pickle(os.environ['MONTHLY_PKL'])[['SITE_ID', 'Year', 'month', 'sm_rz', 'rz_phi']].drop_duplicates(['SITE_ID', 'Year', 'month'])

# ---- 1. tower soil moisture, monthly
neon = pd.read_csv(os.environ['NEON_SWC'])[['SITE_ID', 'Year', 'month', 'profile']].rename(columns={'profile': 'sm_tower'}).dropna()
amf = []
for f in sorted(glob.glob(os.path.join(os.environ['AMF_DIR'], '*_HH.csv.gz'))):
    sid = os.path.basename(f).split('_')[0]
    if sid not in set(S.SITE_ID): continue
    with gzip.open(f, 'rt') as h:
        for k, line in enumerate(h):
            if 'TIMESTAMP' in line: hdr = line.strip().split(','); break
    cols = [c for c in hdr if re.match(r'^SWC(_|$)', c)]
    if not cols: continue
    d = pd.read_csv(f, skiprows=k, usecols=['TIMESTAMP_START'] + cols, na_values=[-9999, '-9999'])
    v = d[cols].where(d[cols] > 0).mean(axis=1) / 100.0
    t = pd.to_datetime(d.TIMESTAMP_START.astype(str), format='%Y%m%d%H%M', errors='coerce')
    m = pd.DataFrame({'Year': t.dt.year, 'month': t.dt.month, 'v': v}).dropna()
    g = m.groupby(['Year', 'month']).v.agg(['mean', 'size']).reset_index()
    g = g[g['size'] >= 240]; g['SITE_ID'] = sid
    amf.append(g.rename(columns={'mean': 'sm_tower'})[['SITE_ID', 'Year', 'month', 'sm_tower']])
tower = pd.concat([neon] + amf, ignore_index=True).drop_duplicates(['SITE_ID', 'Year', 'month'])

# ---- 2-4. fill, saturation, wet-area amplification
W = era.merge(tower, on=['SITE_ID', 'Year', 'month'], how='left')
info = []
for sid, d in W.groupby('SITE_ID'):
    both = d.dropna(subset=['sm_tower', 'sm_rz'])
    if len(both) >= 12 and both.sm_rz.std() > 0:
        a = both.sm_tower.std() / both.sm_rz.std(); b = both.sm_tower.mean() - a * both.sm_rz.mean()
        W.loc[d.index, 'sm_era_matched'] = a * d.sm_rz + b; src = 'tower + matched ERA5-Land'
    else:
        W.loc[d.index, 'sm_era_matched'] = d.sm_rz; src = 'ERA5-Land only'
    info.append(dict(SITE_ID=sid, wetness_source=src, tower_months=int(d.sm_tower.notna().sum()), overlap_months=len(both)))
W['sm'] = W.sm_tower.fillna(W.sm_era_matched)
W['from_tower'] = W.sm_tower.notna()
W['saturation'] = (W.sm / W.rz_phi).clip(0, 1)
W = W.merge(S[['SITE_ID', 'wet_land_1km']], on='SITE_ID', how='left')
W['wetness'] = W.saturation + (1 - W.saturation) * W.wet_land_1km
info = pd.DataFrame(info)
site_w = W.groupby('SITE_ID').agg(wetness=('wetness', 'mean'), saturation=('saturation', 'mean')).reset_index().merge(info, on='SITE_ID')
W.to_csv(f'{OUT}/dynamic_wetness_sitemonth.csv', index=False); site_w.to_csv(f'{OUT}/dynamic_wetness_site.csv', index=False)
print('sites:', site_w.wetness_source.value_counts().to_dict())
print('site-months from tower sensors:', round(W.from_tower.mean(), 3), '| saturation clipped at 1:', int(((W.sm / W.rz_phi) > 1).sum()), 'of', int(W.sm.notna().sum()))

# ---- site-level planned tests
pct = lambda s: s.rank(pct=True) - 0.5
D = S.merge(site_w[['SITE_ID', 'wetness']], on='SITE_ID', how='left')
D['V'] = pct(D[['LAI_peak', 'GPP_gC', 'ET_mm']].rank(pct=True).mean(axis=1, skipna=False))
D['r_dep'] = pct(D.departure)
D = D.dropna(subset=['wetness', 'V', 'departure'])
rows = []
for lab, col in [('dynamic wetness index', 'wetness'), ('wet cover within 1 km (same sites)', 'wet_land_1km')]:
    D['Wx'] = pct(D[col]); m = smf.ols('r_dep ~ Wx * V + C(method)', D).fit(cov_type='HC3'); ci = m.conf_int()
    ph = multipletests([m.pvalues[t] for t in ['Wx', 'V', 'Wx:V']], method='holm')[1]
    for t, nm, h in zip(['Wx', 'V', 'Wx:V'], ['wetness', 'vegetation', 'wetness x vegetation'], ph):
        rows.append(dict(wetness_measure=lab, term=nm, n=int(m.nobs), coef=m.params[t], lo=ci.loc[t, 0], hi=ci.loc[t, 1], p=m.pvalues[t], p_holm=h, R2=m.rsquared))
T1 = pd.DataFrame(rows); T1.to_csv(f'{OUT}/dynamic_wetness_tests_site.csv', index=False)
print('\nSITE LEVEL'); print(T1.round(3).to_string(index=False))

# ---- month-level model
O = pd.read_csv(f'{OUT}/sitemonth_observed.csv').merge(W[['SITE_ID', 'Year', 'month', 'wetness', 'from_tower']], on=['SITE_ID', 'Year', 'month'], how='left')
O = O.dropna(subset=['departure', 'wetness', 'LAI_rel_anom', 'T_anom'])
O['y'] = np.arcsinh(O.departure)
O['wet_site'] = O.groupby('SITE_ID').wetness.transform('mean'); O['wet_anom'] = O.wetness - O.wet_site
for c in ['wet_site', 'wet_anom', 'LAI_rel_anom', 'T_anom']: O[c + '_z'] = (O[c] - O[c].mean()) / O[c].std()
f = 'y ~ wet_site_z + wet_anom_z * LAI_rel_anom_z + T_anom_z + C(method)'
mm = smf.mixedlm(f, O, groups=O.SITE_ID).fit(reml=True); ci = mm.conf_int()
names = {'wet_site_z': 'site-mean wetness (between sites)', 'wet_anom_z': 'wetter than usual (within site)',
         'LAI_rel_anom_z': 'greener than usual', 'wet_anom_z:LAI_rel_anom_z': 'wetter x greener than usual', 'T_anom_z': 'warmer than usual'}
T2 = pd.DataFrame([dict(model='random intercept per site', term=v, coef=mm.params[k], lo=ci.loc[k, 0], hi=ci.loc[k, 1], p=mm.pvalues[k], n_months=int(mm.nobs), n_sites=O.SITE_ID.nunique()) for k, v in names.items()])
O['y_w'] = O.y - O.groupby('SITE_ID').y.transform('mean')
fe = smf.ols('y_w ~ wet_anom_z * LAI_rel_anom_z + T_anom_z', O).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(O.SITE_ID)[0]}); cf = fe.conf_int()
for k in ['wet_anom_z', 'LAI_rel_anom_z', 'wet_anom_z:LAI_rel_anom_z']:
    T2.loc[len(T2)] = dict(model='site fixed effects, site-clustered errors', term=names[k], coef=fe.params[k], lo=cf.loc[k, 0], hi=cf.loc[k, 1], p=fe.pvalues[k], n_months=int(fe.nobs), n_sites=O.SITE_ID.nunique())
T2.to_csv(f'{OUT}/dynamic_wetness_tests_month.csv', index=False)
print('\nMONTH LEVEL (asinh departure, per SD)'); print(T2.round(3).to_string(index=False))
print('share of modelled site-months with tower soil moisture:', round(O.from_tower.mean(), 3))

# ---- quantities quoted in the text: between-site variance share, greenness-temperature correlation,
#      and the greenness x wet-root-zone indicator model (root-zone soil moisture above field capacity)
vb = float(mm.cov_re.iloc[0, 0]); icc = vb / (vb + mm.scale)
r_lt = O[['LAI_rel_anom', 'T_anom']].corr().iloc[0, 1]
fcap = pd.read_pickle(os.environ['MONTHLY_PKL'])[['SITE_ID', 'Year', 'month', 'rz_fc']].drop_duplicates(['SITE_ID', 'Year', 'month'])
Q = O.merge(W[['SITE_ID', 'Year', 'month', 'sm']], on=['SITE_ID', 'Year', 'month'], how='left').merge(fcap, on=['SITE_ID', 'Year', 'month'], how='left').dropna(subset=['sm', 'rz_fc']).copy()
Q['rz_wet'] = (Q.sm > Q.rz_fc).astype(int); Q['G'] = Q.LAI_rel_anom / Q.LAI_rel_anom.std(); Q['Tz'] = Q.T_anom / Q.T_anom.std()
mi = smf.mixedlm('y ~ G * rz_wet + Tz + C(method)', Q, groups=Q.SITE_ID).fit(reml=True)
Q['y_w'] = Q.y - Q.groupby('SITE_ID').y.transform('mean')
fi = smf.ols('y_w ~ G * rz_wet + Tz', Q).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(Q.SITE_ID)[0]})
Gs = {s: d for s, d in Q.groupby('SITE_ID')}; sites = list(Gs); rng = np.random.default_rng(7); B = []
for b in range(1000):
    d = pd.concat([Gs[s].assign(SITE_ID=f'{s}_{i}') for i, s in enumerate(rng.choice(sites, len(sites)))])
    d['y_w'] = d.y - d.groupby('SITE_ID').y.transform('mean'); B.append(smf.ols('y_w ~ G * rz_wet + Tz', d).fit().params['G:rz_wet'])
X = pd.DataFrame([dict(quantity='between-site share of variance (mixed model)', value=icc),
                  dict(quantity='within-site correlation of greenness and temperature anomalies', value=r_lt),
                  dict(quantity='share of modelled site-months with tower soil moisture', value=O.from_tower.mean()),
                  dict(quantity='greenness effect, root zone below field capacity', value=mi.params['G']),
                  dict(quantity='greenness effect, root zone above field capacity', value=mi.params['G'] + mi.params['G:rz_wet']),
                  dict(quantity='greenness x wet root zone interaction', value=mi.params['G:rz_wet']),
                  dict(quantity='interaction p (random intercept)', value=mi.pvalues['G:rz_wet']),
                  dict(quantity='interaction p (site fixed effects, clustered)', value=fi.pvalues['G:rz_wet']),
                  dict(quantity='interaction site-bootstrap 2.5%', value=np.percentile(B, 2.5)),
                  dict(quantity='interaction site-bootstrap 97.5%', value=np.percentile(B, 97.5)),
                  dict(quantity='sites using ERA5-Land only', value=int((info.wetness_source == 'ERA5-Land only').sum()))])
X.to_csv(f'{OUT}/dynamic_wetness_text_quantities.csv', index=False)
print('\nTEXT QUANTITIES'); print(X.round(3).to_string(index=False))
