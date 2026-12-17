"""
16_matched_sites.py -- compare each site with wet cover within 1 km to the most similar site without (plan step 3).
Exact match on ecosystem type and method where possible (else ecosystem type only, flagged); nearest neighbour, with
replacement, in mean air temperature, log10 corrected MAP (00_map_fix.py) and productivity (mean percentile of peak
LAI, GPP and ET), each standardised. Paired Wilcoxon signed-rank test on the departure differences; balance reported as
standardised mean differences before and after matching.
Env: OUT (site_departures.csv, sites_memo_mapfix.csv). Writes matched_pairs.csv and matched_summary.csv.
"""
import os, numpy as np, pandas as pd
from scipy import stats
OUT = os.environ.get('OUT', 'revision_v3')
S = pd.read_csv(f'{OUT}/site_departures.csv').drop(columns=['MAP'], errors='ignore')
S = S.merge(pd.read_csv(f'{OUT}/sites_memo_mapfix.csv')[['SITE_ID', 'MAP']], on='SITE_ID', how='left')
S['lMAP'] = np.log10(S.MAP); S['prod'] = S[['LAI_peak', 'GPP_gC', 'ET_mm']].rank(pct=True).mean(axis=1, skipna=False)
X = ['MAT', 'lMAP', 'prod']; S = S.dropna(subset=X + ['departure']).copy()
Z = (S[X] - S[X].mean()) / S[X].std(); S[[c + '_z' for c in X]] = Z.values
wet, dry = S[S.wet_land_1km > 0], S[S.wet_land_1km == 0]
pairs = []
for _, r in wet.iterrows():
    pool = dry[(dry.EcoType == r.EcoType) & (dry.method == r.method)]; exact = True
    if pool.empty: pool = dry[dry.EcoType == r.EcoType]; exact = False
    if pool.empty: continue
    dist = np.sqrt(((pool[[c + '_z' for c in X]].values - r[[c + '_z' for c in X]].values.astype(float)) ** 2).sum(1))
    j = pool.iloc[int(np.argmin(dist))]
    pairs.append(dict(wet_site=r.SITE_ID, dry_site=j.SITE_ID, EcoType=r.EcoType, method_matched=exact, distance=dist.min(),
                      dep_wet=r.departure, dep_dry=j.departure, diff=r.departure - j.departure,
                      **{f'{c}_wet': r[c] for c in X}, **{f'{c}_dry': j[c] for c in X}))
P = pd.DataFrame(pairs); P.to_csv(f'{OUT}/matched_pairs.csv', index=False)
smd = lambda a, b, c: (a.mean() - b.mean()) / np.sqrt((S[c].var()))
rows = [dict(quantity='pairs', value=len(P)), dict(quantity='pairs matched on method too', value=int(P.method_matched.sum())),
        dict(quantity='distinct dry sites used', value=P.dry_site.nunique()),
        dict(quantity='median paired difference (wet minus dry, mg C m-2 d-1)', value=P['diff'].median()),
        dict(quantity='share of pairs with wet site departing more', value=(P['diff'] > 0).mean()),
        dict(quantity='Wilcoxon p', value=stats.wilcoxon(P['diff']).pvalue)]
for c in X:
    rows += [dict(quantity=f'standardised difference {c}, before matching', value=smd(wet[c], dry[c], c)),
             dict(quantity=f'standardised difference {c}, after matching', value=(P[f'{c}_wet'].mean() - P[f'{c}_dry'].mean()) / S[c].std())]
R = pd.DataFrame(rows); R.to_csv(f'{OUT}/matched_summary.csv', index=False); print(R.round(3).to_string(index=False))
