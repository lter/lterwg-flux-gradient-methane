"""
17_global_table_and_class_estimate.py -- global terms (Table 1) refitted with the corrected soil-sink baseline, a
class-based global estimate, and vegetation at sites without wet cover.
  A. Refit the wet-area + vegetation model (memo_baseline/enhancement/fit_boot.py) on monthly_mapfix.pkl: full fit and
     200 site-group bootstraps. Global terms per point: wet-area term a * wet * mean_month f(T, q10) (exact from monthly T);
     vegetation term (c_root * reach + c_wetplant * wet) * relative LAI * f, using each point's stored central-fit term
     to carry the monthly LAI-temperature covariance (exact at the central fit; approximate for draws with q10 > 1).
     Table 1 central values and coefficient-bootstrap 95% intervals by subset.
  B. MeMo class-value uncertainty: class values drawn from their SDs (200 draws), as in rerun_1124/uncert_v3.py.
  C. Class-based estimate: tower median departure for sites with / without wet cover within 1 km applied to the
     global points of each class (everywhere, and inside the area of applicability only), 95% intervals from
     2,000 resamples of sites.
  D. Sites without wet cover: Spearman of departure with peak LAI, GPP and ET.
Env: OUT, GLOBAL_POINTS (global_points_terms_mapfix.csv), GLOBAL_AOA (global_points_aoa_mapfix.csv), MONTHLY_PKL (monthly_mapfix.pkl).
Writes table1_global_terms_mapfix.csv, global_uncertainty_components_mapfix.csv, class_based_global.csv, dry_site_vegetation.csv.
"""
import os, numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy import stats
OUT = os.environ.get('OUT', 'revision_v3')
G = pd.read_csv(os.environ['GLOBAL_POINTS']); A = pd.read_csv(os.environ['GLOBAL_AOA'])
assert (G[['lat', 'lon']].values == A[['lat', 'lon']].values).all()
conv = (A.St / G.S).values                       # mg C m-2 d-1 at a point -> Tg CH4 yr-1 (upland area of the point)
m = pd.read_pickle(os.environ['MONTHLY_PKL']).dropna(subset=['flux', 'T', 'LAI_rel', 'reach']).reset_index(drop=True)
fT = lambda T, q: np.where(T < 0, 0.1, q ** ((T - 15) / 10))
def fit(d):
    w = 1 / d.groupby('SITE_ID').flux.transform('size').values
    def res(p):
        a, c1, c2, q = p; f = fT(d['T'].values, q)
        return np.sqrt(w) * (d.flux.values - (d.soil_sink_MeMo2.values + a * d.wet_land.values * f + (c1 * d.LAI_rel.values * d.reach.values + c2 * d.LAI_rel.values * d.wet_land.values) * f))
    return least_squares(res, [10, 2, 10, 2], bounds=([0, 0, 0, 1], [500, 500, 500, 5]), loss='soft_l1', f_scale=1.0).x
p0 = fit(m); rng = np.random.default_rng(3); groups = m.group.unique(); B = []
for b in range(200):
    gs = rng.choice(groups, len(groups))
    B.append(fit(pd.concat([m[m.group == g].assign(SITE_ID=lambda x, k=k: x.SITE_ID + f'_{k}') for k, g in enumerate(gs)])))
B = np.array(B); print('central fit (a, c_root, c_wetplant, q10):', np.round(p0, 3), '| draws with q10 > 1:', round(float((B[:, 3] > 1 + 1e-6).mean()), 3))
Tm = G[[f'T{i}' for i in range(1, 13)]].values; mf = lambda q: fT(Tm, q).mean(1)
a0, c10, c20, q0 = p0
assert np.allclose(a0 * G.wet_land.values * mf(q0), G.W.values, rtol=1e-3, atol=1e-6), 'global W not from this fit'
ap = (c10 * G.reach.values + c20 * G.wet_land.values) * G.LAIrel_mean.values * mf(q0)
r = np.where(ap > 0, G.V.values / np.where(ap > 0, ap, 1), 0.0)
terms = lambda p: (p[0] * G.wet_land.values * mf(p[3]), r * (p[1] * G.reach.values + p[2] * G.wet_land.values) * G.LAIrel_mean.values * mf(p[3]))
Wc, Vc = terms(p0); S_ = G.S.values * conv
BW = np.array([terms(p)[0] * conv for p in B]); BV = np.array([terms(p)[1] * conv for p in B])
band = pd.cut(G.lat, [-56, -23.5, 23.5, 50, 75], labels=['Southern extratropics', 'Tropics', 'Northern temperate', 'Northern boreal/Arctic'])
subsets = [('All uplands', np.ones(len(G), bool)), ('Inside site domain', G.inside.values.astype(bool)), ('Outside site domain', ~G.inside.values.astype(bool)),
           ('Inside area of applicability', A.aoa_model_all.values.astype(bool))] + [(f'{k} (land cover)', (G.grp == k).values) for k in ['Forest', 'Grassland', 'Shrubland', 'Tundra']] + [(str(b), (band == b).values) for b in band.cat.categories]
rows = []
for lab, mk in subsets:
    w, v = (Wc * conv)[mk].sum(), (Vc * conv)[mk].sum(); bw, bv = BW[:, mk].sum(1), BV[:, mk].sum(1)
    rows.append(dict(subset=lab, area_Mkm2=A.A[mk].sum(), soil_sink=S_[mk].sum(), wet_area_term=w, wet_lo=np.percentile(bw, 2.5), wet_hi=np.percentile(bw, 97.5),
                     veg_term=v, veg_lo=np.percentile(bv, 2.5), veg_hi=np.percentile(bv, 97.5), net=S_[mk].sum() + w + v,
                     net_lo=S_[mk].sum() + np.percentile(bw + bv, 2.5), net_hi=S_[mk].sum() + np.percentile(bw + bv, 97.5)))
T1 = pd.DataFrame(rows); T1.to_csv(f'{OUT}/table1_global_terms_mapfix.csv', index=False); print(T1.round(1).to_string(index=False))
cl = G.memo_class.unique(); rS = np.random.default_rng(9)
Sd = np.array([((G.S.values + G.memo_class.map(dict(zip(cl, rS.normal(0, 1, len(cl))))).values * G.memo_sd.values) * conv).sum() for _ in range(200)])
net_c = S_.sum() + (Wc * conv).sum() + (Vc * conv).sum(); allB = S_.sum() + BW.sum(1) + BV.sum(1)
U = pd.DataFrame([dict(component='model coefficients (200 site-group bootstraps)', net=net_c, net_lo=np.percentile(allB, 2.5), net_hi=np.percentile(allB, 97.5)),
                  dict(component='MeMo class values (200 draws from class SDs)', net=net_c, net_lo=np.percentile(Sd, 2.5) + net_c - S_.sum(), net_hi=np.percentile(Sd, 97.5) + net_c - S_.sum())])
U.to_csv(f'{OUT}/global_uncertainty_components_mapfix.csv', index=False); print(U.round(1).to_string(index=False))
S = pd.read_csv(f'{OUT}/site_departures.csv'); wm, dm_ = S[S.wet_land_1km > 0].departure.values, S[S.wet_land_1km == 0].departure.values
cw = (G.wet_land_raw > 0).values; ins = A.aoa_model_all.values.astype(bool)
est = lambda a, b, mk: S_.sum() + (np.where(cw, a, b) * conv)[mk].sum()
rng = np.random.default_rng(11); BB = [(np.median(rng.choice(wm, len(wm))), np.median(rng.choice(dm_, len(dm_)))) for _ in range(2000)]
C = []
for lab, mk in [('class medians everywhere', np.ones(len(G), bool)), ('class medians inside the area of applicability only', ins)]:
    c = est(np.median(wm), np.median(dm_), mk); bb = [est(a, b, mk) for a, b in BB]
    C.append(dict(scenario=lab, net=c, net_lo=np.percentile(bb, 2.5), net_hi=np.percentile(bb, 97.5), offset=c - S_.sum(),
                  offset_from_no_wet_cover_class=(np.median(dm_) * conv)[mk & ~cw].sum(), median_wet=np.median(wm), median_dry=np.median(dm_)))
C = pd.DataFrame(C); C.to_csv(f'{OUT}/class_based_global.csv', index=False); print(C.round(2).to_string(index=False))
D = S[S.wet_land_1km == 0]; rows = []
for v in ['LAI_peak', 'GPP_gC', 'ET_mm']:
    ok = D[[v, 'departure']].dropna(); rr, pp = stats.spearmanr(ok[v], ok.departure); rows.append(dict(variable=v, n=len(ok), rho=rr, p=pp))
V = pd.DataFrame(rows); V.to_csv(f'{OUT}/dry_site_vegetation.csv', index=False); print(V.round(3).to_string(index=False))
