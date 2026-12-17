import warnings; warnings.filterwarnings('ignore')
exec(open('/home/claude/nd/daily_models.py').read())
O=A[A.obs_day&A[ANOM].notna().all(axis=1)&A.log_wtd.notna()].reset_index(drop=True)
ALL=A[A[ANOM].notna().all(axis=1)&A.log_wtd.notna()].reset_index(drop=True)
E=O[O.method=='EC']; G=O[O.method=='GF']; GA=ALL[ALL.method=='GF']
w=1/E.groupby('SITE_ID').SITE_ID.transform('size').values
gm=pd.read_csv('/home/claude/fx/neon_month_sign.csv')[['SITE_ID','Year','month','src']].rename(columns={'src':'msrc'})
rows=[]
for fname,f in [('anomalies+season',ANOM),('anomalies+season+water table/root',ANOM+WT)]:
    m=rf(300).fit(E[f].values,E.src.astype(int).values,sample_weight=w/w.mean())
    p=m.predict_proba(G[f].values)[:,1]; y=G.src.astype(int).values; c=G.confident.values
    pa=m.predict_proba(GA[f].values)[:,1]
    mm=GA.assign(p=pa).groupby(['SITE_ID','Year','month']).p.mean().reset_index().merge(gm,on=['SITE_ID','Year','month'])
    gs=G.assign(p=p).groupby('SITE_ID').agg(y=('src','mean'),p=('p','mean'))
    gsm=mm.groupby('SITE_ID').agg(y=('msrc','mean'),p=('p','mean'))
    r=dict(features=fname,GF_days_AUC=roc_auc_score(y,p),GF_confident_days_AUC=roc_auc_score(y[c],p[c]),GF_months_AUC=roc_auc_score(mm.msrc.astype(int),mm.p),
           GF_site_r_days=np.corrcoef(gs.y,gs.p)[0,1],GF_site_r_months=np.corrcoef(gsm.y,gsm.p)[0,1])
    rows.append(r); print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},flush=True)
    if 'water' in fname:
        out=gsm.join(gs,lsuffix='_month',rsuffix='_day'); out.round(2).to_csv('ec_model_on_gf_sites.csv')
        print(out.sort_values('p_month').round(2).to_string())
pd.DataFrame(rows).round(3).to_csv('ec_trained_predict_gf.csv',index=False)
