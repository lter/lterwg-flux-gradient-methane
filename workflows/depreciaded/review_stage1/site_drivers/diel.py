import pandas as pd,numpy as np
from scipy.stats import spearmanr
rows=[]
def summarize(d,meth,fx,hourcol):
    for s,g in d.groupby('SITE_ID'):
        g=g.dropna(subset=[fx,'SW','VPD','Tsoil'])
        if len(g)<200: continue
        day=g[g.SW>50]; night=g[g.SW<=5]
        hr=g.groupby(hourcol)[fx].median()
        r=dict(SITE_ID=s,method=meth,n_hh=len(g),day_mean=day[fx].mean(),night_mean=night[fx].mean(),
               day_minus_night=day[fx].mean()-night[fx].mean(),peak_hour=float(hr.idxmax()),
               rho_SW=spearmanr(g[fx],g.SW)[0],rho_VPD=spearmanr(g[fx],g.VPD)[0],rho_Tsoil=spearmanr(g[fx],g.Tsoil)[0],
               # within-day coupling: remove daily mean, then correlate with VPD anomaly (transpiration-driven diel signal)
               rho_VPD_within_day=spearmanr(g[fx]-g.groupby('day')[fx].transform('mean'),g.VPD-g.groupby('day').VPD.transform('mean'))[0],
               spikiness=(g[fx].quantile(.99)-g[fx].median())/(g[fx].quantile(.75)-g[fx].quantile(.25)+1e-9),
               skew=g[fx].skew())
        rows.append(r)
n=pd.read_pickle('/home/claude/nd/neon_30min.pkl'); n=n[n.obs]; n['hour']=n.lst.dt.hour+n.lst.dt.minute/60
summarize(n,'GF','CH4_mgC_30min','hour')
e=pd.read_pickle('/home/claude/ec/ec_full.pkl'); e=e[e.obs].copy(); e['fx']=e.FCH4_mgC_30min*(1800/e.res_s); e['hour']=e.lst.dt.hour+e.lst.dt.minute/60; e['day']=e.lst.dt.floor('D')
summarize(e,'EC','fx','hour')
r=pd.DataFrame(rows); r.to_csv('site_diel_coupling.csv',index=False); print(r.round(2).to_string(index=False))
