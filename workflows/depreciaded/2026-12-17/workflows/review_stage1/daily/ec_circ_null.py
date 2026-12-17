import warnings; warnings.filterwarnings('ignore')
exec(open('/home/claude/nd/daily_models.py').read())
rng=np.random.default_rng(11)
O=A[A.obs_day&A[ANOM].notna().all(axis=1)&A.log_wtd.notna()].reset_index(drop=True); E=O[O.method=='EC'].reset_index(drop=True)
obs=metrics(E,loso(E,ANOM,n=60)[0]); print('obs',round(obs['AUC'],3),round(obs['AUC_conf'],3),flush=True)
null=[]
for i in range(20):
    y=E.src.astype(int).values.copy()
    for st in E.SITE_ID.unique():
        k=np.where((E.SITE_ID==st).values)[0]; y[k]=np.roll(y[k],rng.integers(1,len(k)))
    m=metrics(E,loso(E,ANOM,y=y,n=60)[0],y=y); null.append(m); print(i,round(m['AUC'],3),round(m['AUC_conf'],3),flush=True)
pd.DataFrame(null).to_csv('null_circshift_EC.csv',index=False); pd.DataFrame([obs]).to_csv('obs60_EC_ANOM.csv',index=False)
