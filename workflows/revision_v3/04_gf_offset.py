"""04_gf_offset.py: which conclusions survive a fixed bias in GF CH4 fluxes?

The CH4 validation towers lack the inlet heights needed for good CH4 gradient fluxes, so a GF-EC offset
cannot be estimated from them. Instead every GF flux is shifted by a fixed amount (negative = GF reads too
high) and the main results are recomputed: share of sites and observed months above MeMo, the
wetland-within-1-km association, the vegetation association at weak sites, and the GF-EC difference.
EC fluxes are left unchanged. Reads the tables from 01-02. Writes gf_offset_sensitivity.csv.
"""
import os, numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu
OUT = os.environ.get('OUT', 'revision_v3')
S0 = pd.read_csv(f'{OUT}/site_departures_indexed.csv', index_col='SITE_ID')
O0 = pd.read_csv(f'{OUT}/sitemonth_observed.csv')
cut = lambda f: pd.cut(f, [-np.inf, -1, 0, 5, np.inf], labels=['strong sink', 'weak sink', 'weak source', 'strong source']).astype(str)
rows = []
for off in [-3, -2, -1.5, -1, -0.5, 0, 0.5, 1, 2]:
    S = S0.copy(); O = O0.copy()
    g = S.method == 'GF'; S.loc[g, 'flux'] += off
    S['departure'] = S.flux - S.memo; S['cls'] = cut(S.flux)
    go = O.method == 'GF'; O.loc[go, 'departure'] += off
    wk = S[S.cls.str.startswith('weak')]
    gf, ec = S[g], S[~g]
    rows.append(dict(offset=off,
        share_sites_above_all=(S.departure > 0).mean(), share_sites_above_GF=(gf.departure > 0).mean(),
        median_departure_GF=gf.departure.median(), median_departure_EC=ec.departure.median(),
        share_months_above_all=(O.departure > 0).mean(), share_months_above_GF=(O[go].departure > 0).mean(),
        n_weak_source=(S.cls == 'weak source').sum(), n_weak_sink=(S.cls == 'weak sink').sum(),
        n_strong_sink=(S.cls == 'strong sink').sum(), n_strong_source=(S.cls == 'strong source').sum(),
        rho_wetland_all=spearmanr(S.wet_land_1km, S.departure)[0], p_wetland_all=spearmanr(S.wet_land_1km, S.departure)[1],
        rho_veg_weak=spearmanr(wk.veg_index, wk.departure)[0], p_veg_weak=spearmanr(wk.veg_index, wk.departure)[1],
        n_weak=len(wk), p_GF_vs_EC=mannwhitneyu(gf.departure, ec.departure).pvalue))
R = pd.DataFrame(rows); R.to_csv(f'{OUT}/gf_offset_sensitivity.csv', index=False)
pd.set_option('display.width', 250); print(R.round(3).to_string(index=False))
print('GF offset that would centre the GF median departure on zero:', round(-S0[S0.method == 'GF'].departure.median(), 2))
