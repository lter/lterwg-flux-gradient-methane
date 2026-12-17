"""
figures/sfig16.py -- Supplementary Fig. 16 (sensitivity to a gradient-flux offset). Reads OUT/gf_offset_sensitivity.csv
(04_gf_offset.py). Writes OUT/figures/sfig16_gf_offset.png.
  a  share of sites (all, GF) and of observed months above the soil sink vs the offset applied to GF fluxes
  b  Spearman rho of departure with wet cover (all sites) and with the vegetation index (weak sites); filled p < 0.05
"""
from _common import *
G = pd.read_csv(f'{OUT}/gf_offset_sensitivity.csv'); print(G[['offset', 'share_sites_above_all', 'rho_wetland_all', 'rho_veg_weak']].round(2).to_string(index=False))
fig, ax = plt.subplots(1, 2, figsize=(S.W, 2.9), gridspec_kw=dict(wspace=0.75, left=0.08, right=0.8, top=0.88, bottom=0.18))
a, b = ax
for col, lab, c_, ls, dy in [('share_sites_above_all', 'All sites', S.INK, '-', 0.04), ('share_sites_above_GF', 'GF sites (dashed)', S.INK, '--', -0.03), ('share_months_above_all', 'Observed\nmonths', '#8a8a86', '-', -0.07)]:
    a.plot(G.offset, G[col], color=c_, ls=ls, marker='o', ms=3.5, lw=1.3); a.text(G.offset.iloc[-1] + 0.12, G[col].iloc[-1] + dy, lab, color=c_, va='center', fontsize=S.FS - 0.5)
a.axvline(0, color='#8a8a86', lw=0.7, ls='--'); a.axhline(0.5, color='#bdbdb8', lw=0.6, ls=':'); a.set_ylim(0, 1.02)
a.set_xlabel('GF offset (mg C m\u207b\u00b2 d\u207b\u00b9)'); a.set_ylabel('Share above soil sink'); S.title(a, 'a', 'Most sites stay above')
for col, pc, lab, c_ in [('rho_wetland_all', 'p_wetland_all', 'Wet cover, all sites', '#009E73'), ('rho_veg_weak', 'p_veg_weak', 'Vegetation, weak sites', '#7b4f9d')]:
    b.plot(G.offset, G[col], color=c_, lw=1.3, zorder=2)
    for _, r in G.iterrows(): b.scatter(r.offset, r[col], s=24, color=c_ if r[pc] < 0.05 else 'white', edgecolor=c_, lw=1.1, zorder=3)
    b.text(G.offset.iloc[-1] + 0.12, G[col].iloc[-1], lab, color=c_, va='center', fontsize=S.FS - 0.5)
b.axvline(0, color='#8a8a86', lw=0.7, ls='--'); b.axhline(0, color='#bdbdb8', lw=0.6); b.set_ylim(-0.05, 0.65)
b.set_xlabel('GF offset (mg C m\u207b\u00b2 d\u207b\u00b9)'); b.set_ylabel('Spearman \u03c1 with departure'); S.title(b, 'b', 'Wet-cover link holds')
fig.savefig(f'{FIG}/sfig16_gf_offset.png'); print('ok')
