"""Build fig3_long.csv, the input to Fig. 3 (now drawn by workflows/revision_v3/figures/fig3.R).

Rows (flux in mg C m-2 d-1, emission positive):
  Chambers      SMUD soil-chamber records (Studies_and_Fluxes_cleaned.xlsx), selected as in
                workflows/09_NEON_FLUXNETComparison.R: finite Annual, not eddy covariance,
                Groffman and Striegl rows dropped (their values are in the literature list below),
                upland ecosystems only; Tundra counted under both Shrubland and Grassland/Savanna.
                Lab-copy Annual is divided by 0.75 (the CH4->C factor was applied twice;
                see SMUD_unit_check.md).  rec = 'smud' + spreadsheet row index.
                Plus five published chamber values from 09 (rec 'lit0'..'lit4').
  Process model MeMo v1.0 class means (Murguia-Flores et al. 2018, Table 9), mg CH4 m-2 yr-1
                -> -x*12/16/365.  Tundra under both Shrubland and Grassland/Savanna.
  GF / EC       Site-mean total CH4 flux from sites_memo.csv (KONA and US-JRn excluded);
                towers with de Martonne aridity MAP/(MAT+10) < 15 go to Arid
                (only where MAT > -10 C; colder towers keep their land-cover class).
Usage: python make_fig3_long.py SMUD_XLSX SITES_MEMO_CSV [OUT_CSV]
"""
import sys, pandas as pd, numpy as np
smud_xlsx, sites_memo = sys.argv[1], sys.argv[2]
out = sys.argv[3] if len(sys.argv) > 3 else 'fig3_long.csv'

def eco_groups(e):
    if e in ('Forest', 'Rainforest', 'Woodland'): return ['Forest']
    if e in ('Grassland', 'Savanna'): return ['Grassland/Savanna']
    if e in ('Shrub', 'Shrubland'): return ['Shrubland']
    if e == 'Tundra': return ['Shrubland', 'Grassland/Savanna']
    if e in ('Desert', 'Bare'): return ['Arid']
    return []          # cropland, wetland, urban, other: not upland

s = pd.read_excel(smud_xlsx, sheet_name='Sheet1')
keep = (s.Annual.notna() & np.isfinite(pd.to_numeric(s.Annual, errors='coerce'))
        & ~s.Paper_author.fillna('').str.contains('Groffman|Striegl')
        & ~s.Flux_method.fillna('').str.contains('Eddy covariance'))
rows = []
for i, r in s[keep].iterrows():
    for g in eco_groups(r.Ecosystem):
        rows.append(dict(ecosystem_group=g, source_row='Chambers', flux=r.Annual / 0.75, rec=f'smud{i}'))
umol_ch4_h_to_mgC_d = 12.011e-3 * 24
lit = [('Forest', -1.50), ('Forest', -1.26), ('Arid', -0.435), ('Grassland/Savanna', -0.548),
       ('Forest', -10 * umol_ch4_h_to_mgC_d)]          # last: Sundqvist et al. 2015, SE-Nor chambers
rows += [dict(ecosystem_group=g, source_row='Chambers', flux=f, rec=f'lit{k}') for k, (g, f) in enumerate(lit)]

memo = [('Tropical deciduous forest', 602, 'Forest'), ('Open shrubland', 518, 'Shrubland'),
        ('Temperate broadleaf forest', 512, 'Forest'), ('Savanna', 500, 'Grassland/Savanna'),
        ('Dense shrubland', 481, 'Shrubland'), ('Grassland/steppe', 392, 'Grassland/Savanna'),
        ('Temperate needleleaf forest', 347, 'Forest'), ('Tropical evergreen forest', 332, 'Forest'),
        ('Temperate deciduous forest', 321, 'Forest'), ('Boreal deciduous forest', 282, 'Forest'),
        ('Boreal evergreen forest', 269, 'Forest'), ('Mixed forest', 182, 'Forest'),
        ('Tundra', 176, 'TUNDRA'), ('Polar desert/rock/ice', 105, 'Arid')]
for k, (cls, up, g) in enumerate(memo):
    for gg in (['Shrubland', 'Grassland/Savanna'] if g == 'TUNDRA' else [g]):
        rows.append(dict(ecosystem_group=gg, source_row='Process model', flux=-up * 12 / 16 / 365, rec=f'memo{k}'))

m = pd.read_csv(sites_memo)
m = m[~m.SITE_ID.isin(['KONA', 'US-JRn'])]
ai = m.MAP / (m.MAT + 10)          # de Martonne; undefined/negative where MAT <= -10 C
grp = np.where((m.MAT > -10) & (ai < 15), 'Arid', m.EcoType.replace({'Grassland': 'Grassland/Savanna'}))
for (_, r), g in zip(m.iterrows(), grp):
    rows.append(dict(ecosystem_group=g, source_row=f'{r.method} towers', flux=r.flux, rec=r.SITE_ID))
d = pd.DataFrame(rows)
d.to_csv(out, index=False)
print(d.groupby(['source_row', 'ecosystem_group']).size().to_string())
