"""
15_global_classes_figure.py -- final Results figure: where upland flux is expected to depart from the soil sink.
(a) Global non-cropland upland points (4,537, area-weighted) inside the area of applicability of the tower model, split by
whether any wetland or open water lies within 1 km (ESA WorldCover, the same measure as at the towers); points outside
grey; towers as triangles. (b) Tower departures from MeMo by the same class (bars: medians).
Env: OUT (site_departures.csv), GLOBAL_POINTS, GLOBAL_AOA. Writes global_departure_classes.png and global_departure_classes.csv.
"""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
OUT = os.environ.get('OUT', 'revision_v3')
A = pd.read_csv(os.environ['GLOBAL_AOA']); G = pd.read_csv(os.environ['GLOBAL_POINTS'])
assert (G[['lat', 'lon']].values == A[['lat', 'lon']].values).all()
Q = pd.concat([A.reset_index(drop=True), G[['wet_land', 'wet_land_raw']].reset_index(drop=True)], axis=1)
Q['wet'] = np.where(Q.wet_land_raw > 0, 'wet cover', 'no wet cover'); ins = Q.aoa_model_all.astype(bool)
S = pd.read_csv(f'{OUT}/site_departures.csv'); S['wet'] = np.where(S.wet_land_1km > 0, 'wet cover', 'no wet cover')
Q.to_csv(f'{OUT}/global_departure_classes.csv', index=False)
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'axes.labelsize': 9, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
                     'legend.fontsize': 7.5, 'savefig.dpi': 400, 'savefig.bbox': 'tight', 'axes.spines.top': False, 'axes.spines.right': False})
WET, DRY, OUTC = '#17656f', '#d2b77a', '#e4e4e4'
o, i0, i1 = Q[~ins], Q[ins & (Q.wet == 'no wet cover')], Q[ins & (Q.wet == 'wet cover')]
sh = lambda d: d.A.sum() / Q.A[ins].sum() * 100
fig = plt.figure(figsize=(7.2, 6.4)); gs = fig.add_gridspec(2, 2, height_ratios=[1.45, 1], width_ratios=[1, 1.25], hspace=0.12, wspace=0.1)
ax = fig.add_subplot(gs[0, :]); bx = fig.add_subplot(gs[1, 0]); lx = fig.add_subplot(gs[1, 1]); lx.axis('off')
for d, c in [(o, OUTC), (i0, DRY), (i1, WET)]: ax.scatter(d.lon, d.lat, s=3.2, c=c, lw=0, rasterized=True)
ax.scatter(S.lon, S.lat, s=14, marker='^', facecolor='white', edgecolor='black', lw=0.7, zorder=5)
ax.set_xlim(min(-170, Q.lon.min(), S.lon.min()) - 3, 181); ax.set_ylim(min(-56, Q.lat.min()) - 2, max(78, S.lat.max()) + 3)
ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]
ax.set_title('Where upland flux is expected to depart from the soil sink', loc='left')
ax.text(-0.03, 1.0, 'a', transform=ax.transAxes, fontweight='bold', fontsize=10, va='bottom', ha='right')
h = [Line2D([], [], marker='o', ls='', mfc=WET, mec=WET, ms=5, label=f'Wet cover within 1 km ({sh(i1):.0f}% of area)'),
     Line2D([], [], marker='o', ls='', mfc=DRY, mec=DRY, ms=5, label=f'No wet cover within 1 km ({sh(i0):.0f}%)'),
     Line2D([], [], marker='o', ls='', mfc=OUTC, mec='#b0b0b0', ms=5, label='Outside conditions sampled by towers'),
     Line2D([], [], marker='^', ls='', mfc='white', mec='black', ms=5, label=f'Towers (n = {len(S)})')]
lx.legend(handles=h, loc='center left', frameon=False, handletextpad=0.4, labelspacing=0.9, title='Panel a', title_fontsize=8, alignment='left')
f = np.arcsinh; tk = [-5, -1, 0, 1, 5, 20, 50]
for k, (lab, col) in enumerate([('no wet cover', DRY), ('wet cover', WET)]):
    v = S[S.wet == lab].departure.values; x = k + np.random.default_rng(1 + k).uniform(-0.13, 0.13, len(v))
    bx.scatter(x, f(v), s=10, c=col, edgecolor='#333333' if lab == 'no wet cover' else 'none', lw=0.3, alpha=0.9, zorder=3)
    bx.plot([k - 0.25, k + 0.25], [f(np.median(v))] * 2, c='black', lw=1.6, zorder=4)
bx.axhline(0, c='#8c6d46', lw=1, ls='--', zorder=1); bx.text(-0.52, 0.12, 'MeMo', color='#6e5536', fontsize=7, ha='left', va='bottom')
bx.set_yticks(f(np.array(tk))); bx.set_yticklabels([str(t) for t in tk]); bx.set_ylim(f(-12), f(90)); bx.set_xlim(-0.55, 1.55)
lab_n = lambda lab: f"n = {(S.wet == lab).sum()}, {(S[S.wet == lab].departure > 0).mean() * 100:.0f}% above"
bx.set_xticks([0, 1]); bx.set_xticklabels([f'No wet cover\n{lab_n("no wet cover")}', f'Wet cover\n{lab_n("wet cover")}'])
bx.set_ylabel('Departure from MeMo\n(mg C m$^{-2}$ d$^{-1}$)'); bx.set_title('Tower evidence (bars: medians)', loc='left')
bx.text(-0.3, 1.0, 'b', transform=bx.transAxes, fontweight='bold', fontsize=10, va='bottom', ha='right')
fig.savefig(f'{OUT}/global_departure_classes.png'); plt.close(fig)
print('area shares inside AOA: wet', round(sh(i1), 1), '| dry', round(sh(i0), 1), '| median departure wet', round(S[S.wet == 'wet cover'].departure.median(), 2), 'dry', round(S[S.wet == 'no wet cover'].departure.median(), 2))
