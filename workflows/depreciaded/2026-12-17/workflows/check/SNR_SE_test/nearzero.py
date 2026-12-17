import os, glob, numpy as np, pandas as pd
W=os.environ['HOME']+'/work'
src=open(f'{W}/analyze.py').read(); exec(src.split("rows, ret = [], []")[0])   # reuse can, lin_ccc, despike
pt=pd.read_csv(f'{W}/pair_table.csv'); rshp=set(map(tuple,pt[(pt.CCC_SD>=.5)|(pt.CCC_HY>=.5)][['Site','Approach','gas','dLevelsAminusB']].values))
out=[]
for f in sorted(glob.glob(f'{W}/ex/*_*.csv')):
    site,app=os.path.basename(f)[:-4].split('_'); d=pd.read_csv(f,low_memory=False)
    d=d[d.gas.isin(['CO2','H2O'])]
    for c in ['dConc','dConc_sd','vari_A','vari_B','numSamp_A','numSamp_B','dConc.tracer','dConc.tracer_sd','ustar_interp','ustar_threshold','FG_mean','EC_mean']:
        if c in d: d[c]=pd.to_numeric(d[c],errors='coerce')
    d=d[d.dLevelsAminusB.isin(set(can.dLevelsAminusB[can.Site==site]))&(d.TowerPosition_A!=d.TowerPosition_B)&(d.ustar_interp>=d.ustar_threshold)&np.isfinite(d.FG_mean)&np.isfinite(d.EC_mean)].copy()
    se=np.sqrt(d.vari_A/d.numSamp_A+d.vari_B/d.numSamp_B)
    d['snr_sd']=d.dConc.abs()/d.dConc_sd; d['snr_se']=d.dConc.abs()/se
    d['tsnr_sd']=d['dConc.tracer'].abs()/d['dConc.tracer_sd'] if app=='MBR' else np.inf
    # |EC| decile within site x gas (truth-based "near zero")
    d['ecbin']=d.groupby('gas').EC_mean.transform(lambda s: pd.qcut(s.abs(),10,labels=False,duplicates='drop'))
    d['row']=np.arange(len(d)); d['Site']=site; d['Approach']=app
    for filt,kg in [('SD','sd'),('HY','se')]:
        x=despike(d[(d['snr_'+kg]>=3)&(d['tsnr_sd']>=3)])
        d[filt]=d.row.isin(x.row)
    out.append(d[['Site','Approach','gas','dLevelsAminusB','ecbin','EC_mean','FG_mean','SD','HY']])
D=pd.concat(out); D['rshp']=[t in rshp for t in zip(D.Site,D.Approach,D.gas,D.dLevelsAminusB)]
D.to_csv(f'{W}/nearzero_rows.csv.gz',index=False)
pd.set_option('display.width',200)
def summ(X,lab):
    print(f'\n===== {lab}  (n rows={len(X)})')
    r=X.groupby(['gas','ecbin'])[['SD','HY']].mean().mul(100).round(1).unstack(0)
    print('% of windows retained by |EC| decile (0 = nearest zero):\n',r.to_string())
    rows=[]
    for (g,b),G in X.groupby(['gas','ecbin']):
        for f in ['SD','HY']:
            k=G[G[f]]
            if len(k)<20: continue
            rows.append(dict(gas=g,ecbin=b,filt=f,n=len(k),EC_mean=k.EC_mean.mean(),FG_mean=k.FG_mean.mean(),bias=(k.FG_mean-k.EC_mean).mean(),
                             medFG=k.FG_mean.median(),MAE=(k.FG_mean-k.EC_mean).abs().mean(),signagree=(np.sign(k.FG_mean)==np.sign(k.EC_mean)).mean()))
    R=pd.DataFrame(rows); print('\nNear-zero bins 0-2: kept windows vs EC\n',R[R.ecbin<=2].round(3).to_string(index=False))
    # representativeness: share of retained windows that are truly near zero (|EC| bottom 30%)
    for f in ['SD','HY']:
        k=X[X[f]]; print(f'{f}: share of retained windows with |EC| in bottom 30% = {100*(k.ecbin<=2).mean():.1f}%  (unbiased = 30%)')
    # mean flux bias of the retained set vs the true mean of all windows (per site x gas, then averaged)
    for f in ['SD','HY']:
        a=X.groupby(['Site','gas']).apply(lambda G: pd.Series({'true':G.EC_mean.mean(),'EC_kept':G[G[f]].EC_mean.mean(),'FG_kept':G[G[f]].FG_mean.mean()}),include_groups=False)
        a['sel_bias']=a.EC_kept-a.true; a['tot_bias']=a.FG_kept-a.true
        print(f'{f}: |selection bias| of retained EC vs all-window EC, median over site×gas: CO2 {a.xs("CO2",level=1).sel_bias.abs().median():.3f}  H2O {a.xs("H2O",level=1).sel_bias.abs().median():.3f}'
              f' | |GF kept − true mean|: CO2 {a.xs("CO2",level=1).tot_bias.abs().median():.3f}  H2O {a.xs("H2O",level=1).tot_bias.abs().median():.3f}')
summ(D,'ALL pairs'); summ(D[D.rshp],'RSHP pairs only (RSHP under SD or HY)')
