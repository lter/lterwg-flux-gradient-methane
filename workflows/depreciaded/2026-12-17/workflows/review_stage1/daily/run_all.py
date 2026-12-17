import warnings; warnings.filterwarnings('ignore')
exec(open('/home/claude/nd/daily_models.py').read())
rng=np.random.default_rng(7)
O=A[A.obs_day&A[ANOM].notna().all(axis=1)&A.log_wtd.notna()].reset_index(drop=True)
print('obs days',len(O),O.groupby('method').SITE_ID.nunique().to_dict(),flush=True)
res=[]
for setname,d in [('EC',O[O.method=='EC']),('GF',O[O.method=='GF']),('GF+EC',O)]:
    for fname,f in [('anomalies+season',ANOM),('anomalies+season+water table/root',ANOM+WT)]:
        p,_=loso(d,f); r=dict(data=setname,features=fname,sites=d.SITE_ID.nunique(),days=len(d)); r.update(metrics(d,p)); res.append(r)
        print({k:(round(v,3) if isinstance(v,float) else v) for k,v in r.items()},flush=True)
pd.DataFrame(res).round(3).to_csv('daily_loso_main.csv',index=False)
# monthly aggregation from daily predictions (GF+EC, both feature sets)
ALL=A[A[ANOM].notna().all(axis=1)&A.log_wtd.notna()].reset_index(drop=True)
mon=[]
for fname,f in [('anomalies+season',ANOM),('anomalies+season+water table/root',ANOM+WT)]:
    _,pa=loso(O,f,predict_all=ALL); ALL['p_'+fname]=pa
ALL.to_pickle('alldays_pred.pkl')
print('saved predictions',flush=True)
# nulls (60 trees)
def circ(d):
    y=d.src.astype(int).values.copy()
    for st in d.SITE_ID.unique():
        k=np.where((d.SITE_ID==st).values)[0]
        if len(k)>1: y[k]=np.roll(y[k],rng.integers(1,len(k)))
    return y
obsA=metrics(O,loso(O,ANOM,n=60)[0]); obsW=metrics(O,loso(O,ANOM+WT,n=60)[0])
print('obs60 ANOM',obsA,'\nobs60 WT',obsW,flush=True)
E=O[O.method=='EC'].reset_index(drop=True); obsWE=metrics(E,loso(E,ANOM+WT,n=60)[0]); print('obs60 EC WT',obsWE,flush=True)
nullA=[];nullW=[];nullWE=[]
for i in range(20):
    y=circ(O); p,_=loso(O,ANOM,y=y,n=60); m=metrics(O,p,y=y); nullA.append(m)
    sites=O.SITE_ID.unique(); attr=O.groupby('SITE_ID')[WT].first().loc[sites]; perm=attr.copy(); perm.index=rng.permutation(sites)
    D=O.drop(columns=WT).merge(perm,left_on='SITE_ID',right_index=True,how='left')
    p,_=loso(D,ANOM+WT,n=60); mW=metrics(D,p); nullW.append(mW)
    attrE=E.groupby('SITE_ID')[WT].first(); pe=attrE.copy(); pe.index=rng.permutation(attrE.index.values)
    DE=E.drop(columns=WT).merge(pe,left_on='SITE_ID',right_index=True,how='left'); mWE=metrics(DE,loso(DE,ANOM+WT,n=60)[0]); nullWE.append(mWE)
    pd.DataFrame(nullWE).to_csv('null_attrperm_EC.csv',index=False)
    print(i,'ECattr AUC',round(mWE['AUC'],3),'conf',round(mWE['AUC_conf'],3))
    print(i,'circ AUC',round(m['AUC'],3),'conf',round(m['AUC_conf'],3),'| attrperm AUC',round(mW['AUC'],3),'site_r',round(mW['site_r'],3),flush=True)
    pd.DataFrame(nullA).to_csv('null_circshift.csv',index=False); pd.DataFrame(nullW).to_csv('null_attrperm.csv',index=False)
pd.DataFrame([dict(model='ANOM',**obsA),dict(model='ANOM+WT',**obsW),dict(model='EC ANOM+WT',**obsWE)]).to_csv('obs_60trees.csv',index=False)
print('done',flush=True)
