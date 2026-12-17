# Site classes from monthly flux (same month selection as monthly_wet.py): flux = mean of site-month fluxes (mg C m-2 d-1)
import pandas as pd,numpy as np,sys
ecm=sys.argv[1] if len(sys.argv)>1 else '/home/claude/ec/ec_monthly.csv'
nf=pd.read_csv('/home/claude/fx/neon_month_sign.csv')[['SITE_ID','Year','month','g','EcoType']].assign(method='GF')
e=pd.read_csv(ecm); e=e[e.month_observed_at_site&(e.f_obs>=0.10)][['SITE_ID','Year','month','g']].assign(method='EC')
e=e.merge(pd.read_csv('/home/claude/ec/ec_sites.csv')[['SITE_ID','EcoType']],on='SITE_ID')
y=pd.concat([nf,e]); y['days']=pd.to_datetime(dict(year=y.Year,month=y.month,day=1)).dt.days_in_month; y['flux']=y.g*1000/y.days
s=y.groupby(['SITE_ID','method','EcoType']).agg(months=('flux','size'),flux=('flux','mean'),pct_src_months=('flux',lambda x:(x>0).mean())).reset_index()
s['gC_yr']=s.flux*365/1000
s['cls']=pd.cut(s.flux,[-np.inf,-1,0,5,np.inf],labels=['strong sink','weak sink','weak source','strong source']).astype(str)
old=pd.read_csv('/home/claude/site/site_classes.csv')
s=s.merge(old[['SITE_ID','lat','lon','group']],on='SITE_ID',how='left')
s.to_csv(sys.argv[2] if len(sys.argv)>2 else 'site_classes_new.csv',index=False)
