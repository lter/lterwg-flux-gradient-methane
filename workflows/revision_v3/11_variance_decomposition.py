"""
11_variance_decomposition.py -- how much of the variation in monthly departures (asinh scale) lies between and
within sites, and how much of each the measured drivers explain (random-intercept models with and without terms).
Env: OUT (sitemonth_observed.csv, dynamic_wetness_sitemonth.csv, site_departures.csv). Writes variance_decomposition.csv.
"""
import os, numpy as np, pandas as pd, statsmodels.formula.api as smf
OUT = os.environ.get('OUT', 'revision_v3')
W = pd.read_csv(f'{OUT}/dynamic_wetness_sitemonth.csv')[['SITE_ID', 'Year', 'month', 'wetness']]
S = pd.read_csv(f'{OUT}/site_departures.csv')
Q = pd.read_csv(f'{OUT}/sitemonth_observed.csv').drop(columns=['wet_land_1km'], errors='ignore')
Q = Q.merge(W, on=['SITE_ID', 'Year', 'month'], how='left').merge(S[['SITE_ID', 'wet_land_1km']], on='SITE_ID')
Q = Q.dropna(subset=['departure', 'wetness', 'LAI_rel_anom', 'T_anom']).copy(); Q['y'] = np.arcsinh(Q.departure)
Q['wet_anom'] = Q.wetness - Q.groupby('SITE_ID').wetness.transform('mean'); Q['Wc'] = Q.wet_land_1km.rank(pct=True)
for c in ['wet_anom', 'LAI_rel_anom', 'T_anom', 'Wc']: Q[c + '_z'] = (Q[c] - Q[c].mean()) / Q[c].std()
def comps(f):
    m = smf.mixedlm(f, Q, groups=Q.SITE_ID).fit(reml=True); return float(m.cov_re.iloc[0, 0]), m.scale
b0, w0 = comps('y ~ 1'); b1, _ = comps('y ~ C(method)'); b2, _ = comps('y ~ C(method) + Wc_z')
b3, w3 = comps('y ~ C(method) + Wc_z + wet_anom_z + LAI_rel_anom_z + T_anom_z'); tot = b0 + w0
dry = S[S.wet_land_1km == 0]
V = pd.DataFrame([dict(quantity='between-site share of variance (no drivers)', value=b0 / tot),
    dict(quantity='within-site share of variance (no drivers)', value=w0 / tot),
    dict(quantity='between-site variance explained by method', value=1 - b1 / b0),
    dict(quantity='between-site variance added by wet cover within 1 km', value=(b1 - b2) / b0),
    dict(quantity='within-site variance explained by wetness, greenness and temperature anomalies', value=1 - w3 / w0),
    dict(quantity='unexplained share of total, between sites', value=b3 / tot),
    dict(quantity='unexplained share of total, within sites', value=w3 / tot),
    dict(quantity='sites without wet cover', value=len(dry)), dict(quantity='median departure, sites without wet cover', value=dry.departure.median()),
    dict(quantity='share above soil sink, sites without wet cover', value=(dry.departure > 0).mean()),
    dict(quantity='site-months', value=len(Q)), dict(quantity='sites', value=Q.SITE_ID.nunique())])
V.to_csv(f'{OUT}/variance_decomposition.csv', index=False); print(V.round(3).to_string(index=False))
