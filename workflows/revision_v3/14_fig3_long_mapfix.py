"""
14_fig3_long_mapfix.py -- rebuild the tower rows of the Fig. 3 input with corrected MAP (00_map_fix.py).
Chamber and process-model rows do not depend on tower MAP and are copied unchanged from the existing fig3_long.csv;
tower rows are rebuilt with the rule of review_stage1/fig3_soilsink_benchmarks/make_fig3_long.py
(de Martonne aridity MAP/(MAT + 10) < 15, only where MAT > -10 C, goes to Arid).
Usage: python 14_fig3_long_mapfix.py OLD_FIG3_LONG SITES_MEMO_MAPFIX OUT_CSV
"""
import sys, numpy as np, pandas as pd
old, sites, out = sys.argv[1:4]
d = pd.read_csv(old); keep = d[~d.source_row.str.endswith('towers')]
m = pd.read_csv(sites); m = m[~m.SITE_ID.isin(['KONA', 'US-JRn'])]
ai = m.MAP / (m.MAT + 10)
grp = np.where((m.MAT > -10) & (ai < 15), 'Arid', m.EcoType.replace({'Grassland': 'Grassland/Savanna'}))
t = pd.DataFrame(dict(ecosystem_group=grp, source_row=m.method.values + ' towers', flux=m.flux.values, rec=m.SITE_ID.values))
new = pd.concat([keep, t], ignore_index=True); new.to_csv(out, index=False)
oldt = d[d.source_row.str.endswith('towers')].set_index('rec').ecosystem_group
moved = t.set_index('rec').ecosystem_group; moved = moved[moved != oldt.reindex(moved.index)]
print('rows', len(new), '(old', len(d), ') | towers that changed group:', moved.to_dict())
print(new.groupby(['source_row', 'ecosystem_group']).size().to_string())
