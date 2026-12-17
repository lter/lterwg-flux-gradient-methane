"""
figures/fig4.py -- Fig. 4 (where upland towers depart from the soil sink). Reads OUT/site_departures.csv and
OUT/mechanism_planned.csv (07_mechanism.py). Writes OUT/figures/fig4_where.png.
  a  departure vs wetland + open water within 1 km (all sites), symmetric-log axes, Spearman rho
  b  departure vs vegetation index (mean percentile of peak LAI, GPP, ET, as in 07), Spearman rho
  c  planned-model coefficients (rank scale, HC3 95% CI) with Holm-adjusted p
"""
from _common import *
from scipy.stats import spearmanr
S_ = pd.read_csv(f'{OUT}/site_departures.csv')
S_['wet_pct'] = 100 * S_.wet_land_1km
S_['veg'] = S_[['LAI_peak', 'GPP_gC', 'ET_mm']].rank(pct=True).mean(axis=1, skipna=False)
P = pd.read_csv(f'{OUT}/mechanism_planned.csv'); P = P[P.scale == 'rank'].set_index('term')
ra = spearmanr(S_.wet_pct, S_.departure); dv = S_.dropna(subset=['veg']); rb = spearmanr(dv.veg, dv.departure)
print('a rho', round(ra[0], 2), 'n', len(S_), '| b rho', round(rb[0], 2), 'p', round(rb[1], 3), 'n', len(dv)); print(P[['coef', 'lo', 'hi', 'p_holm', 'n']].round(3))
fig, ax = plt.subplots(1, 3, figsize=(S.W, 2.9), gridspec_kw=dict(width_ratios=[1.1, 1.1, 0.85], wspace=0.55, left=0.115, right=0.975, top=0.88, bottom=0.3))
a, b, c = ax
pts(a, S_, 'wet_pct', 'departure'); a.set_xscale('symlog', linthresh=1); a.set_xlim(-0.2, 150)
a.set_xticks([0, 1, 10, 100]); a.set_xticklabels(['0', '1', '10', '100'])
pts(b, dv, 'veg', 'departure'); b.set_xlim(0, 1)
for x_ in (a, b):
    x_.set_yscale('symlog', linthresh=1); x_.set_yticks([-10, -1, 0, 1, 10, 100]); x_.set_yticklabels(['\u221210', '\u22121', '0', '1', '10', '100'])
    x_.axhline(0, color='#8a8a86', lw=0.7, ls='--', zorder=1); x_.set_ylim(-14, 600)
a.set_xlabel('Wetland + open water within 1 km (%)'); a.set_ylabel('Departure from soil sink\n(mg C m\u207b\u00b2 d\u207b\u00b9)')
b.set_xlabel('Vegetation index (percentile)')
a.text(0.97, 0.97, f'\u03c1 = {ra[0]:.2f}, n = {len(S_)}', transform=a.transAxes, ha='right', va='top', fontsize=S.FS - 0.5)
b.text(0.97, 0.97, f'\u03c1 = {rb[0]:.2f}, n = {len(dv)}', transform=b.transAxes, ha='right', va='top', fontsize=S.FS - 0.5)
S.title(a, 'a', 'Rises with wet cover'); S.title(b, 'b', 'Vegetation index')
lab = {'W': 'Wetness', 'V': 'Vegetation', 'W:V': 'Wetness \u00d7\nvegetation'}
for i, t in enumerate(['W', 'V', 'W:V']):
    r = P.loc[t]; sig = r.p_holm < 0.05
    c.plot([r.lo, r.hi], [i, i], color=S.INK, lw=1.4); c.scatter([r.coef], [i], s=30, color=S.INK if sig else 'white', edgecolor=S.INK, lw=1.1, zorder=3)
    c.text(r.hi + 0.06, i, f'p = {r.p_holm:.3f}' if r.p_holm < 0.01 else f'p = {r.p_holm:.2f}', va='center', fontsize=S.FS - 1)
c.axvline(0, color='#8a8a86', lw=0.7, ls='--'); c.set_yticks(range(3)); c.set_yticklabels([lab[t] for t in ['W', 'V', 'W:V']]); c.invert_yaxis()
c.set_xlim(-0.4, 2.6); c.set_ylim(2.5, -0.5); c.set_xlabel(f'Effect on ranked\ndeparture (n = {int(P.n.iloc[0])})'); S.title(c, 'c', 'Planned model')
legend(fig)
fig.savefig(f'{FIG}/fig4_where.png'); print('ok')
