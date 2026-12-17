import os, glob, numpy as np, pandas as pd
W = os.environ['HOME'] + '/work'
can = pd.read_csv(f'{W}/canopy_commbined.csv')
can = can[can.Canopy_L1 != 'WW'][['Site','dLevelsAminusB','Canopy_L1']].drop_duplicates(['Site','dLevelsAminusB'])

def lin_ccc(x, y):
    n = len(x); mx, my = x.mean(), y.mean()
    sx2 = x.var(ddof=1)*(n-1)/n; sy2 = y.var(ddof=1)*(n-1)/n
    sxy = np.cov(x, y, ddof=1)[0,1]*(n-1)/n
    return 2*sxy/(sx2 + sy2 + (mx-my)**2)

def despike(d, k=6, min_n=20):
    hr = d['timeEndA.local'].str[11:13].astype(float); mo = d['timeEndA.local'].str[5:7].astype(float)
    d = d.assign(_dn=np.where(hr.between(7,18),'day','night'),
                 _se=pd.cut(mo%12, [-1,1,4,7,10,12], labels=['W','Sp','Su','A','W2']).astype(str).str.replace('W2','W'))
    g = d.groupby(['gas','dLevelsAminusB','_dn','_se'])['FG_mean']
    med = g.transform('median'); mad = g.transform(lambda s: 1.4826*np.median(np.abs(s-np.median(s)))); n = g.transform('count')
    keep = (n < min_n) | ((d.FG_mean-med).abs() <= k*np.maximum(mad, 1e-6))
    return d[keep].drop(columns=['_dn','_se'])

rows, ret = [], []
for f in sorted(glob.glob(f'{W}/ex/*_*.csv')):
    site, app = os.path.basename(f)[:-4].split('_')
    d = pd.read_csv(f, low_memory=False)
    for c in ['dConc','dConc_sd','vari_A','vari_B','numSamp_A','numSamp_B','dConc.tracer','dConc.tracer_sd','ustar_interp','ustar_threshold','FG_mean','EC_mean']:
        if c in d: d[c] = pd.to_numeric(d[c], errors='coerce')
    pairs = set(can.dLevelsAminusB[can.Site == site])
    d = d[d.dLevelsAminusB.isin(pairs) & (d.TowerPosition_A != d.TowerPosition_B) & (d.ustar_interp >= d.ustar_threshold)
          & np.isfinite(d.FG_mean)].copy()
    se = np.sqrt(d.vari_A/d.numSamp_A + d.vari_B/d.numSamp_B)
    d['snr_sd'] = d.dConc.abs()/d.dConc_sd
    d['snr_se'] = d.dConc.abs()/se
    if app == 'MBR':
        ratio = se/np.sqrt(d.vari_A + d.vari_B)          # SE/SD of this window, applied to the tracer SD
        d['tsnr_sd'] = d['dConc.tracer'].abs()/d['dConc.tracer_sd']
        d['tsnr_se'] = d['dConc.tracer'].abs()/(d['dConc.tracer_sd']*ratio)
    else:
        d['tsnr_sd'] = d['tsnr_se'] = np.inf
    for filt,(kg,kt) in {'SD':('sd','sd'),'SE':('se','se'),'HY':('se','sd')}.items():
        x = d[(d['snr_'+kg] >= 3) & (d['tsnr_'+kt] >= 3)]
        x = despike(x)
        for gas in ['CO2','H2O','CH4']:
            ret.append(dict(Site=site, Approach=app, gas=gas, filter=filt, n_base=(d.gas==gas).sum(), n_kept=(x.gas==gas).sum()))
        for (gas, pr), g in x[x.gas.isin(['CO2','H2O'])].groupby(['gas','dLevelsAminusB']):
            g = g[np.isfinite(g.EC_mean)]
            if len(g) < 30: ccc = np.nan
            else: ccc = lin_ccc(g.EC_mean.values, g.FG_mean.values)
            rows.append(dict(Site=site, Approach=app, gas=gas, dLevelsAminusB=pr, filter=filt, n=len(g), CCC=ccc,
                             bias=(g.FG_mean-g.EC_mean).mean(), rmse=np.sqrt(((g.FG_mean-g.EC_mean)**2).mean())))
R = pd.DataFrame(rows); T = pd.DataFrame(ret)
R.to_csv(f'{W}/ccc_sd_vs_se.csv', index=False); T.to_csv(f'{W}/retention_sd_vs_se.csv', index=False)
w = R.pivot_table(index=['Site','Approach','gas','dLevelsAminusB'], columns='filter', values=['CCC','n','rmse']).reset_index()
w.columns = ['_'.join([c for c in col if c]) for col in w.columns]
w = w.merge(can, on=['Site','dLevelsAminusB'], how='left')
w.to_csv(f'{W}/ccc_wide.csv', index=False)
print(T.groupby(['gas','Approach','filter'])[['n_base','n_kept']].sum().assign(pct=lambda t: (100*t.n_kept/t.n_base).round(1)).to_string())
ok = w.dropna(subset=['CCC_SD','CCC_SE','CCC_HY'])
ok = ok.assign(R_SD=ok.CCC_SD>=0.5, R_SE=ok.CCC_SE>=0.5, R_HY=ok.CCC_HY>=0.5)
print('\npairs with CCC under both:', len(ok))
print(pd.crosstab([ok.gas], [ok.R_SD, ok.R_SE], rownames=['gas'], colnames=['RSHP_SD','RSHP_SE']).to_string())
print('\nmean CCC by gas/approach:\n', ok.groupby(['gas','Approach'])[['CCC_SD','CCC_SE','CCC_HY']].mean().round(3).to_string())
print('\ncorr CCC_SD vs CCC_SE:', ok.groupby('gas').apply(lambda g: round(np.corrcoef(g.CCC_SD,g.CCC_SE)[0,1],3)).to_dict())
print('\nsites with >=1 RSHP:', {g:(ok[ok.gas==g].groupby('Site').R_SD.any().sum(), ok[ok.gas==g].groupby('Site').R_SE.any().sum()) for g in ['CO2','H2O']})
best = ok.sort_values('CCC_SD').groupby(['Site','gas']).tail(1)[['Site','gas','Approach','dLevelsAminusB']]
bestSE = ok.sort_values('CCC_SE').groupby(['Site','gas']).tail(1)[['Site','gas','Approach','dLevelsAminusB']]
m = best.merge(bestSE, on=['Site','gas'], suffixes=('_SD','_SE'))
print('\nsame top pair per site×gas:', ((m.Approach_SD==m.Approach_SE)&(m.dLevelsAminusB_SD==m.dLevelsAminusB_SE)).mean().round(2), 'of', len(m))

# --- validation: sampled SD-filter CCC vs full-data published CCC
ref = pd.read_csv(f'{W}/ref_ccc.csv').rename(columns={'CCC_old':'CCC_full','n':'n_full'})
v = ok.merge(ref[['Site','Approach','gas','dLevelsAminusB','CCC_full','n_full']], on=['Site','Approach','gas','dLevelsAminusB'], how='inner')
v = v.dropna(subset=['CCC_full'])
print('\nVALIDATION pairs:', len(v), ' r(CCC_SD sample, CCC full) =', round(np.corrcoef(v.CCC_SD, v.CCC_full)[0,1],3),
      ' MAE =', round((v.CCC_SD-v.CCC_full).abs().mean(),3))
print('RSHP agreement sample-SD vs full:', ((v.CCC_SD>=0.5)==(v.CCC_full>=0.5)).mean().round(3))
print(pd.crosstab(v.CCC_full>=0.5, v.CCC_HY>=0.5, rownames=['RSHP_full(SD)'], colnames=['RSHP_sample(SE)']))
v.to_csv(f'{W}/validation.csv', index=False)

print('\nRSHP counts:', ok.groupby('gas')[['R_SD','R_SE','R_HY']].sum().to_string())
print(pd.crosstab(ok.gas,[ok.R_SD,ok.R_HY],rownames=['gas'],colnames=['SD','HY']))
print('\nsites>=1 RSHP (SD,SE,HY):', {g:tuple(int(ok[ok.gas==g].groupby('Site')[c].any().sum()) for c in ['R_SD','R_SE','R_HY']) for g in ['CO2','H2O']})
for c in ['SE','HY']:
    b2 = ok.sort_values('CCC_'+c).groupby(['Site','gas']).tail(1)[['Site','gas','Approach','dLevelsAminusB']]
    mm = best.merge(b2,on=['Site','gas'],suffixes=('_SD','_X'))
    print('same top pair SD vs',c, ((mm.Approach_SD==mm.Approach_X)&(mm.dLevelsAminusB_SD==mm.dLevelsAminusB_X)).sum(),'/',len(mm))
# all pairs that reach n>=30 under each filter (not just those valid under SD)
for c in ['SD','SE','HY']:
    z = w.dropna(subset=['CCC_'+c]); print(c,'pairs with CCC:',len(z),' RSHP:',(z['CCC_'+c]>=0.5).groupby(z.gas).sum().to_dict(),
          ' sites w/ RSHP:',{g:int((z[z.gas==g]['CCC_'+c]>=0.5).groupby(z[z.gas==g].Site).any().sum()) for g in ['CO2','H2O']})
ok[['Site','Approach','gas','dLevelsAminusB','Canopy_L1','n_SD','n_SE','n_HY','CCC_SD','CCC_SE','CCC_HY']].round(3).to_csv(f'{W}/pair_table.csv',index=False)
