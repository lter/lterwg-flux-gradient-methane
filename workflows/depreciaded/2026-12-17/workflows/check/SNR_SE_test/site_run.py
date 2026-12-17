# Full-data SNR filter comparison for one site: SD (current) vs SE vs HY (SE gas, SD tracer)
# Replicates filter_fluxes() + despike_fluxes() + ccc.parms (eval repo) and the no-EC pair rule
# (flow.evaluation.noEC_pair_selection.R). Writes $HOME/work/res/<SITE>.pkl
import sys, os, pickle, numpy as np, pandas as pd
site = sys.argv[1]; H = os.environ['HOME']; W = f'{H}/work'
os.makedirs(f'{W}/res', exist_ok=True)
can = pd.read_csv(f'{W}/canopy_commbined.csv')
can = can[(can.Site == site) & (can.Canopy_L1 != 'WW')][['dLevelsAminusB', 'Canopy_L1']].drop_duplicates('dLevelsAminusB')
lvl = dict(zip(can.dLevelsAminusB, can.Canopy_L1.str[:2]))

def lccc(x, y):
    mx, my = x.mean(), y.mean()
    return 2*np.mean((x-mx)*(y-my)) / (np.mean((x-mx)**2) + np.mean((y-my)**2) + (mx-my)**2)

def despike(d, k=6, min_n=20):
    if len(d) == 0: return d
    g = d.groupby(['gas', 'dLevelsAminusB', 'dn', 'season'], sort=False)['FG_mean']
    med = g.transform('median'); dev = (d.FG_mean - med).abs()
    mad = 1.4826 * dev.groupby([d.gas, d.dLevelsAminusB, d.dn, d.season], sort=False).transform('median')
    n = g.transform('count')
    return d[(n < min_n) | (dev <= k*np.maximum(mad, 1e-6))]

D = {}
for a in ['MBR', 'AE', 'WP']:
    f = f'{W}/full/{site}_{a}.parquet'
    if os.path.exists(f):
        x = pd.read_parquet(f); x['Approach'] = a; D[a] = x
if not D: sys.exit()

# SE of every gas row; exact tracer SE for MBR from the tracer gas's own row (AE, else WP) at the same window & pair
for a, x in D.items():
    for c in x.columns:
        if x[c].dtype == np.float32: x[c] = x[c].astype(np.float64)
    x['se'] = np.sqrt(x.vari_A/x.numSamp_A + x.vari_B/x.numSamp_B)
src = D.get('AE', D.get('WP'))
tr_note = {}
if 'MBR' in D:
    m = D['MBR']
    if src is not None:
        lk = src[['gas', 't', 'dLevelsAminusB', 'se', 'dConc']].rename(columns={'gas': 'tracer', 'se': 'tracer_se', 'dConc': 'dConc.tracer'})
        lk = lk.drop_duplicates(['tracer', 't', 'dLevelsAminusB', 'dConc.tracer'])
        n0 = len(m); m = m.merge(lk, on=['tracer', 't', 'dLevelsAminusB', 'dConc.tracer'], how='left')
        m = m.drop_duplicates(subset=[c for c in m.columns if c != 'tracer_se'])
        tr_note = dict(exact_match=float(m.tracer_se.notna().mean()), rows_changed=len(m) - n0)
    else:
        m['tracer_se'] = np.nan
    # fallback where no match: scale tracer SD by this window's SE/SD ratio
    ratio = m.se / np.sqrt(m.vari_A + m.vari_B)
    m['tracer_se'] = m.tracer_se.fillna(m['dConc.tracer_sd'] * ratio)
    m['tsnr_sd'] = m['dConc.tracer'].abs() / m['dConc.tracer_sd']
    m['tsnr_se'] = m['dConc.tracer'].abs() / m.tracer_se
    D['MBR'] = m
for a, x in D.items():
    if a != 'MBR': x['tsnr_sd'] = np.inf; x['tsnr_se'] = np.inf
    x['snr_sd'] = x.dConc.abs() / x.dConc_sd
    x['snr_se'] = x.dConc.abs() / x.se
    x['EC_mean'] = np.where(x.gas == 'CO2', x.FC_turb_interp, np.where(x.gas == 'H2O', x.FH2O_interp, np.nan))
    ts = pd.to_datetime(x.t, unit='s'); hr = ts.dt.hour; mo = ts.dt.month
    x['dn'] = np.where((hr >= 7) & (hr <= 18), 'day', 'night')
    x['season'] = np.select([mo.isin([12, 1, 2]), mo.isin([3, 4, 5]), mo.isin([6, 7, 8])], ['W', 'Sp', 'Su'], 'A')
    x['t30'] = x.t // 1800
    x['level'] = x.dLevelsAminusB.map(lvl)
    # |EC| decile within site x gas (truth for "near zero"), on the u*-passed base set
    x['ecbin'] = -1
    for g in ['CO2', 'H2O']:
        s = x.gas == g
        if s.sum() > 100:
            x.loc[s, 'ecbin'] = pd.qcut(x.loc[s, 'EC_mean'].abs().rank(method='first'), 10, labels=False)
    D[a] = x

FILT = {'SD': ('sd', 'sd'), 'SE': ('se', 'se'), 'HY': ('se', 'sd')}
out = dict(site=site, tracer=tr_note, pairs=[], retention=[], nearzero=[], selbias=[], noec=[], noec_ens=[], ch4=[])
for fname, (kg, kt) in FILT.items():
    K = {}
    for a, x in D.items():
        keep = (x['snr_'+kg] >= 3) & (x['tsnr_'+kt] >= 3)
        K[a] = despike(x[keep])
        for g in ['CO2', 'H2O', 'CH4']:
            out['retention'].append(dict(filter=fname, Approach=a, gas=g, n_base=int((x.gas == g).sum()), n_kept=int((K[a].gas == g).sum())))
        # near-zero: retention and accuracy by |EC| decile
        b = x[x.gas.isin(['CO2', 'H2O'])][['gas', 'ecbin']].value_counts().rename('n_base')
        k = K[a][K[a].gas.isin(['CO2', 'H2O'])]
        kk = k.assign(err=k.FG_mean-k.EC_mean, aerr=(k.FG_mean-k.EC_mean).abs(),
                      sgn=(np.sign(k.FG_mean) == np.sign(k.EC_mean)).astype(float)).groupby(['gas', 'ecbin']).agg(
            n_kept=('FG_mean', 'size'), sumEC=('EC_mean', 'sum'), sumFG=('FG_mean', 'sum'), sumerr=('err', 'sum'),
            sumaerr=('aerr', 'sum'), sumsgn=('sgn', 'sum'))
        nz = pd.concat([b, kk], axis=1).reset_index().fillna(0); nz['filter'] = fname; nz['Approach'] = a
        out['nearzero'].append(nz)
        # selection bias per gas (this approach): kept-EC mean vs all-window EC mean
        for g in ['CO2', 'H2O']:
            bb = x[x.gas == g]; kg_ = K[a][K[a].gas == g]
            if len(kg_) >= 30:
                out['selbias'].append(dict(filter=fname, Approach=a, gas=g, true=bb.EC_mean.mean(), EC_kept=kg_.EC_mean.mean(),
                                           FG_kept=kg_.FG_mean.mean(), n_kept=len(kg_)))
        # pair CCC vs EC (9 min)
        for (g, p), G in K[a][K[a].gas.isin(['CO2', 'H2O'])].groupby(['gas', 'dLevelsAminusB']):
            G = G[np.isfinite(G.EC_mean)]
            out['pairs'].append(dict(filter=fname, Approach=a, gas=g, dLevelsAminusB=p, level=lvl.get(p), n=len(G),
                                     CCC=lccc(G.EC_mean.values, G.FG_mean.values) if len(G) >= 3 else np.nan,
                                     bias=(G.FG_mean-G.EC_mean).mean(), rmse=np.sqrt(((G.FG_mean-G.EC_mean)**2).mean())))
    # ---- no-EC rule on 30-min means, all three gases
    P = pd.concat([K[a][['gas', 'Approach', 'dLevelsAminusB', 'level', 't30', 'FG_mean', 'EC_mean']] for a in K])
    P30 = P.groupby(['gas', 'Approach', 'dLevelsAminusB', 'level', 't30'], as_index=False).agg(GF=('FG_mean', 'mean'), EC=('EC_mean', 'mean'))
    for g in ['CO2', 'H2O', 'CH4']:
        Pg = P30[P30.gas == g]
        aa = Pg[(Pg.Approach == 'MBR') & (Pg.level == 'AA')]
        if aa.empty: continue
        REF = aa.groupby('t30').GF.mean().rename('REF')
        sel, scaled = [], []
        for (a, p, lv), G in Pg[Pg.Approach != 'MBR'].groupby(['Approach', 'dLevelsAminusB', 'level']):
            G = G.join(REF, on='t30', how='inner')
            n = len(G); c = lccc(G.GF.values, G.REF.values) if n >= 30 else np.nan
            r = np.corrcoef(G.GF, G.REF)[0, 1] if n >= 3 else np.nan
            bsc = np.sign(r)*G.GF.std()/G.REF.std() if n >= 3 else np.nan
            asc = G.GF.mean() - bsc*G.REF.mean() if n >= 3 else np.nan
            out['noec'].append(dict(filter=fname, gas=g, Approach=a, dLevelsAminusB=p, level=lv, n_ref=n, CCC_ref=c, scale_b=bsc))
            if np.isfinite(c) and c >= 0.5:
                sel.append(p)
                s = Pg[(Pg.Approach == a) & (Pg.dLevelsAminusB == p)].copy(); s['GF'] = (s.GF - asc)/bsc; scaled.append(s)
        ens_mbr = aa.groupby('t30').agg(GF=('GF', 'mean'), EC=('EC', 'mean'))
        allp = pd.concat([aa] + scaled) if scaled else aa
        ens_sc = allp.groupby('t30').agg(GF=('GF', 'mean'), EC=('EC', 'mean'))
        row = dict(filter=fname, gas=g, n_sel=len(sel), windows_mbr=len(ens_mbr), windows_ens=len(ens_sc),
                   mean_mbr=ens_mbr.GF.mean(), median_mbr=ens_mbr.GF.median(), mean_ens=ens_sc.GF.mean(), median_ens=ens_sc.GF.median())
        if g != 'CH4':
            e1 = ens_mbr.dropna(); e2 = ens_sc.dropna()
            row.update(CCC_mbr=lccc(e1.EC.values, e1.GF.values) if len(e1) > 30 else np.nan,
                       CCC_ens=lccc(e2.EC.values, e2.GF.values) if len(e2) > 30 else np.nan,
                       ECmean_all=P30[(P30.gas == g)].groupby('t30').EC.mean().mean())
        out['noec_ens'].append(row)
for k in ['pairs', 'retention', 'selbias', 'noec', 'noec_ens']:
    out[k] = pd.DataFrame(out[k]).assign(Site=site)
out['nearzero'] = pd.concat(out['nearzero']).assign(Site=site)
pickle.dump(out, open(f'{W}/res/{site}.pkl', 'wb'))
print(site, 'ok', tr_note)
