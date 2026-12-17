"""
20_global_uncertainty.py -- uncertainty of the global upland terms with the corrected soil-sink baseline
(rerun of review_stage1/rerun_1124/uncert_v3.py with exact terms; replaces the approximation in 17).
Global terms per point, exactly as in memo_baseline/global/upscale.py:
  wet-area  W = a * wet * mean_m f(T_m, q10);  vegetation  V = mean_m (c_root * reach + c_wetplant * wet) * LAIrel_m * f(T_m, q10)
with monthly relative LAI from the rebuilt MODIS climatology (19_global_monthly_lai.py).
Components (net upland term, Tg CH4 yr-1): model coefficients (200 site-group bootstraps), MeMo class values (200 draws
from class SDs), within-site GF ensemble spread (100 refits; each GF site shifted by a random ensemble-member deviation),
interannual variability (100 refits resampling years within sites), WAD2M overlap rule (no hot spots vs no adjustment),
extrapolation (terms only inside the site domain; none in the tropics), the joint Monte Carlo of coefficients, MeMo,
years and GF members (20,000 draws, as in uncert_v3), and leave-tower-out refits (FLUXNET-CH4 towers, EC forests).
Env: OUT, GLOBAL_POINTS, GLOBAL_AOA, MONTHLY_PKL, LAI_MONTHLY, MEMBER_MEANS, FLUXNET_SITES.
Writes global_uncertainty_v4.csv, table1_global_terms_v4.csv, global_leave_out_v4.csv.
"""
import os, numpy as np, pandas as pd
from scipy.optimize import least_squares
OUT = os.environ.get('OUT', 'revision_v3')
G = pd.read_csv(os.environ['GLOBAL_POINTS']); A = pd.read_csv(os.environ['GLOBAL_AOA']); assert (G[['lat', 'lon']].values == A[['lat', 'lon']].values).all()
conv = (A.St / G.S).values
L = pd.read_csv(os.environ['LAI_MONTHLY']).pivot(index='i', columns='month', values='LAI').reindex(range(len(G)))
pk = L.max(axis=1); LR = L.div(pk.replace(0, np.nan), axis=0)
have = L.notna().sum(axis=1).ge(10).values
LR = LR.T.fillna(LR.mean(axis=1)).T.fillna(0).values                   # a missing month takes the point's mean relative LAI
Tm = G[[f'T{i}' for i in range(1, 13)]].values
fT = lambda T, q: np.where(T < 0, 0.1, q ** ((T - 15) / 10))
def terms(p, wet=None):
    a, c1, c2, q = p; f = fT(Tm, q); w = G.wet_land.values if wet is None else wet
    return (a * w[:, None] * f).mean(1), ((c1 * G.reach.values[:, None] + c2 * w[:, None]) * LR * f).mean(1)
m = pd.read_pickle(os.environ['MONTHLY_PKL']).dropna(subset=['flux', 'T', 'LAI_rel', 'reach']).reset_index(drop=True)
def fit(d):
    w = 1 / d.groupby('SITE_ID').flux.transform('size').values
    def res(p):
        a, c1, c2, q = p; f = fT(d['T'].values, q)
        return np.sqrt(w) * (d.flux.values - (d.soil_sink_MeMo2.values + a * d.wet_land.values * f + (c1 * d.LAI_rel.values * d.reach.values + c2 * d.LAI_rel.values * d.wet_land.values) * f))
    return least_squares(res, [10, 2, 10, 2], bounds=([0, 0, 0, 1], [500, 500, 500, 5]), loss='soft_l1', f_scale=1.0).x
S_ = G.S.values * conv; S = S_.sum()
def tot(p, mask=None, wet=None):
    W, V = terms(p, wet); mk = np.ones(len(G), bool) if mask is None else mask; return (W * conv)[mk].sum(), (V * conv)[mk].sum()
enh = lambda p: sum(tot(p))
p0 = fit(m); W0, V0 = tot(p0)
Wst, Vst = terms(p0); print('central fit', np.round(p0, 3), '| rebuilt-LAI vegetation term vs stored (points with >=10 months): ratio of totals',
                           round((Vst * conv)[have].sum() / (G.V.values * conv)[have].sum(), 3), '| points with >=10 LAI months:', int(have.sum()), 'of', len(G))
rows = []
def add(comp, vals, note, absolute=False):
    vals = np.asarray(vals); lo, hi = (np.percentile(vals, [2.5, 97.5]) if len(vals) > 3 else (vals.min(), vals.max()))
    rows.append(dict(component=comp, net_lo=lo if absolute else S + lo, net_hi=hi if absolute else S + hi, note=note))
rng = np.random.default_rng(3); groups = m.group.unique(); Bp = []
for b in range(200):
    gs = rng.choice(groups, len(groups)); Bp.append(fit(pd.concat([m[m.group == g].assign(SITE_ID=lambda x, k=k: x.SITE_ID + f'_{k}') for k, g in enumerate(gs)])))
Bp = np.array(Bp); E = np.array([enh(p) for p in Bp]); add('Model coefficients (site-group bootstrap)', E, '200 refits resampling site groups')
cl = G.memo_class.unique(); rS = np.random.default_rng(9)
Sb = np.array([((G.S.values + G.memo_class.map(dict(zip(cl, rS.normal(0, 1, len(cl))))).values * G.memo_sd.values) * conv).sum() for _ in range(200)])
add('MeMo soil-sink class values', Sb + W0 + V0, 'class SDs, drawn per class', absolute=True)
M = pd.read_csv(os.environ['MEMBER_MEANS']); M['dev'] = (M.member_mean - M.groupby('SITE_ID').member_mean.transform('mean')) * 12.011 * 86400 / 1000
devs = {k: v.dev.values for k, v in M.groupby('SITE_ID')}; gfs = m.loc[m.method == 'GF', 'SITE_ID'].unique(); rm = np.random.default_rng(11); E3 = []
for b in range(100):
    mm = m.copy(); sh = {x: rm.choice(devs[x]) if x in devs else 0.0 for x in gfs}
    mm.loc[mm.method == 'GF', 'flux'] += mm.loc[mm.method == 'GF', 'SITE_ID'].map(sh).values; E3.append(enh(fit(mm)))
E3 = np.array(E3); add('Within-site GF ensemble spread (pairs x approaches)', E3, f'100 refits; {sum(len(devs.get(x, [0])) > 1 for x in gfs)} of {len(gfs)} GF sites have >1 member')
ry = np.random.default_rng(5); m['SY'] = m.SITE_ID + '_' + m.Year.astype(str); sy = m.groupby('SITE_ID').SY.unique(); E2 = []
for b in range(100):
    parts = [m[m.SY == y].assign(SITE_ID=s) for s, ys in sy.items() for y in ry.choice(ys, len(ys))]; E2.append(enh(fit(pd.concat(parts))))
E2 = np.array(E2); add('Interannual (years resampled within sites)', E2, '100 refits')
lo = S + sum(tot(p0, wet=np.zeros(len(G)))); hi = S + sum(tot(p0, wet=G.wet_land_raw.values))
rows.append(dict(component='WAD2M overlap rule', net_lo=lo, net_hi=hi, note='hot spots all inside WAD2M (low) vs no hot-spot adjustment (high)'))
ins = G.inside.values.astype(bool); trop = (G.lat.abs() < 23.5).values
rows.append(dict(component='Extrapolation outside site domain', net_lo=S + sum(tot(p0, ins)), net_hi=S + W0 + V0, note='enhancement 0 outside the site domain (low) vs full model'))
rows.append(dict(component='Tropical extrapolation', net_lo=S + sum(tot(p0, ~trop)), net_hi=S + W0 + V0, note='enhancement 0 in the tropics (low) vs full model'))
k = np.random.default_rng(7)
mc = np.array([Sb[k.integers(len(Sb))] + E[k.integers(len(E))] + (E2[k.integers(len(E2))] - np.median(E2)) + (E3[k.integers(len(E3))] - np.median(E3)) for _ in range(20000)])
rows.append(dict(component='Combined (coefficients + MeMo + interannual + GF members)', net_lo=np.percentile(mc, 2.5), net_hi=np.percentile(mc, 97.5), note=f'median {np.median(mc):.1f}; 20,000 draws'))
U = pd.DataFrame(rows); U.insert(1, 'net_central', S + W0 + V0); U.to_csv(f'{OUT}/global_uncertainty_v4.csv', index=False)
pd.set_option('display.width', 250); print(U.round(1).to_string(index=False))
band = pd.cut(G.lat, [-56, -23.5, 23.5, 50, 75], labels=['Southern extratropics', 'Tropics', 'Northern temperate', 'Northern boreal/Arctic'])
subsets = [('All uplands', np.ones(len(G), bool)), ('Inside site domain', ins), ('Outside site domain', ~ins), ('Inside area of applicability', A.aoa_model_all.values.astype(bool))] + \
          [(f'{c} (land cover)', (G.grp == c).values) for c in ['Forest', 'Grassland', 'Shrubland', 'Tundra']] + [(str(b), (band == b).values) for b in band.cat.categories]
BW = np.array([terms(p)[0] * conv for p in Bp]); BV = np.array([terms(p)[1] * conv for p in Bp]); Wc, Vc = terms(p0); T = []
for lab, mk in subsets:
    w, v = (Wc * conv)[mk].sum(), (Vc * conv)[mk].sum(); bw, bv = BW[:, mk].sum(1), BV[:, mk].sum(1)
    T.append(dict(subset=lab, area_Mkm2=A.A[mk].sum(), soil_sink=S_[mk].sum(), wet_area_term=w, wet_lo=np.percentile(bw, 2.5), wet_hi=np.percentile(bw, 97.5),
                  veg_term=v, veg_lo=np.percentile(bv, 2.5), veg_hi=np.percentile(bv, 97.5), net=S_[mk].sum() + w + v))
T = pd.DataFrame(T); T.to_csv(f'{OUT}/table1_global_terms_v4.csv', index=False); print(T.round(1).to_string(index=False))
fx = pd.read_csv(os.environ['FLUXNET_SITES']).SITE_ID; six = [s for s in fx if s in set(m.SITE_ID) and not s.startswith('US-')]
eco = pd.read_csv(f'{OUT}/site_departures.csv').set_index('SITE_ID'); ecf = [s for s in eco.index if eco.EcoType[s] == 'Forest' and eco.method[s] == 'EC' and s in set(m.SITE_ID)]
fxf = [s for s in six if eco.EcoType.get(s) == 'Forest']; LO = []
for lab, drop in [(f'without the {len(six)} FLUXNET-CH4 towers ({", ".join(six)})', six), (f'without the {len(fxf)} FLUXNET-CH4 forests', fxf)] + [(f'without {s}', [s]) for s in fxf] + [(f'without all {len(ecf)} EC forest towers', ecf)]:
    LO.append(dict(refit=lab, net=S + enh(fit(m[~m.SITE_ID.isin(drop)]))))
LO = pd.DataFrame(LO); LO.to_csv(f'{OUT}/global_leave_out_v4.csv', index=False); print(LO.round(1).to_string(index=False))
