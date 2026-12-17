"""
figures/fig5.py -- Fig. 5 (when upland towers depart from the soil sink; observed site-months only). Reads
OUT/when_by_month.csv, OUT/when_site_share_above.csv (03_when.py), OUT/dynamic_wetness_tests_month.csv and
OUT/dynamic_wetness_text_quantities.csv (09_dynamic_wetness.py). Writes OUT/figures/fig5_when.png.
"""
from _common import *
MO = pd.read_csv(f'{OUT}/when_by_month.csv'); WS = pd.read_csv(f'{OUT}/when_site_share_above.csv')
WS = WS.merge(pd.read_csv(f'{OUT}/site_departures.csv')[['SITE_ID', 'EcoType']], on='SITE_ID')
DM = pd.read_csv(f'{OUT}/dynamic_wetness_tests_month.csv'); DM = DM[DM.model == 'random intercept per site'].set_index('term')
icc = pd.read_csv(f'{OUT}/dynamic_wetness_text_quantities.csv').set_index('quantity').value['between-site share of variance (mixed model)']
print(MO.groupby('method').share_above.agg(['min', 'max']).round(2)); print(WS.groupby('cls').share_above.median().round(2)); print(DM[['coef', 'lo', 'hi']].round(2)); print('ICC', round(icc, 3))
fig, ax = plt.subplots(1, 3, figsize=(S.W, 2.9), gridspec_kw=dict(width_ratios=[1, 1, 1.1], wspace=0.55, left=0.085, right=0.985, top=0.88, bottom=0.3))
a, b, c = ax
for m, col, mk in [('EC', '#8a8a86', '^'), ('GF', S.INK, 'o')]:
    q = MO[MO.method == m]; a.plot(q.month, q.share_above, color=col, lw=1.4, marker=mk, ms=4, mfc='white' if m == 'EC' else col, mec=col, label=m)
    a.text(12.4, q[q.month == 12].share_above.iloc[0], m, color=col, va='center', fontsize=S.FS - 0.5)
a.axhline(0.5, color='#8a8a86', lw=0.7, ls='--'); a.set_ylim(0, 1.02); a.set_xlim(0.5, 13.3)
a.set_xticks([1, 4, 7, 10]); a.set_xticklabels(['Jan', 'Apr', 'Jul', 'Oct']); a.set_ylabel('Share of months above soil sink')
S.title(a, 'a', 'Above in every season')
rng = np.random.default_rng(0)
for i, cl in enumerate(S.CL):
    q = WS[WS.cls == cl].copy(); q['x'] = i + rng.uniform(-0.18, 0.18, len(q)); pts(b, q, 'x', 'share_above', s=20)
    b.plot([i - 0.28, i + 0.28], [q.share_above.median()] * 2, color=S.INK, lw=2, zorder=4)
b.axhline(0.5, color='#8a8a86', lw=0.7, ls='--'); b.set_xticks(range(4)); b.set_xticklabels(['strong\nsink', 'weak\nsink', 'weak\nsource', 'strong\nsource'])
b.set_ylim(-0.03, 1.05); b.set_ylabel("Share of site's months above"); S.title(b, 'b', 'By site class')
T = [('site-mean wetness (between sites)', 'Wetness index', 'between'), ('wetter than usual (within site)', 'Wetter', 'within'),
     ('greener than usual', 'Greener', 'within'), ('warmer than usual', 'Warmer', 'within')]
for i, (t, lab, sc) in enumerate(T):
    r = DM.loc[t]; y = i + (0.6 if sc == 'within' else 0)
    c.plot([r.lo, r.hi], [y, y], color=S.INK, lw=1.4); c.scatter([r.coef], [y], s=28, color=S.INK, zorder=3)
c.axvline(0, color='#8a8a86', lw=0.7, ls='--'); c.set_yticks([0, 1.6, 2.6, 3.6]); c.set_yticklabels([x[1] for x in T])
c.text(-0.43, -0.55, f'Between sites ({100 * icc:.0f}% of variance)', ha='left', va='center', fontsize=S.FS - 1, color='#6b6b6b', style='italic')
c.text(-0.43, 1.05, 'Within sites', ha='left', va='center', fontsize=S.FS - 1, color='#6b6b6b', style='italic')
c.set_ylim(4.1, -0.9)
c.set_xlabel('Effect per SD, asinh(departure)'); c.set_xlim(-0.45, 0.95)
S.title(c, 'c', 'Drivers')
legend(fig)
fig.savefig(f'{FIG}/fig5_when.png'); print('ok')
