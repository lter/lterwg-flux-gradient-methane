import pandas as pd,numpy as np,glob
R=pd.read_csv('site_rootzone_soil.csv')
# --- monthly soil moisture, 4 ERA5-Land layers
n=pd.read_csv('/home/claude/gw/era5_deep_monthly.csv',parse_dates=['time']).rename(columns={'soil_moisture_0_to_7cm':'sm1','soil_moisture_7_to_28cm':'sm2','soil_moisture_28_to_100cm':'sm3','soil_moisture_100_to_255cm':'sm4'})
dd=pd.read_csv('/mnt/user-data/uploads/MaloneLab--Research--FluxGradient/METHANE_v3b_bouchet/review_stage1/site_drivers/ec_era5land_deep_daily.csv',parse_dates=['time'])
dd=dd.set_index('time').groupby('SITE_ID')[['sm_28_100','sm_100_255']].resample('MS').mean().reset_index().rename(columns={'sm_28_100':'sm3','sm_100_255':'sm4'})
top=[]
for f in glob.glob('/home/claude/ec/era5_*.csv'):
    s=f.split('era5_')[1][:-4]; e=pd.read_csv(f,usecols=['time','soil_moisture_0_to_7cm','soil_moisture_7_to_28cm'],parse_dates=['time'])
    m=e.set_index('time').resample('MS').mean().reset_index().rename(columns={'soil_moisture_0_to_7cm':'sm1','soil_moisture_7_to_28cm':'sm2'}); m['SITE_ID']=s; top.append(m)
ec=pd.concat(top).merge(dd,on=['SITE_ID','time'],how='inner')
sm=pd.concat([n,ec]); sm['Year']=sm.time.dt.year; sm['month']=sm.time.dt.month
sm=sm.merge(R[['SITE_ID','rz_depth_m','rz_phi','rz_fc','phi_sub','fc_sub']],on='SITE_ID')
LB=[(0,.07),(.07,.28),(.28,1.0),(1.0,2.55)]
def rz(r):
    w=np.array([max(min(b,r.rz_depth_m)-a,0) for a,b in LB]); w=w/w.sum(); return float(np.dot(w,[r.sm1,r.sm2,r.sm3,r.sm4]))
sm['sm_rz']=sm.apply(rz,axis=1)
sm['sat_rz']=sm.sm_rz/sm.rz_phi                         # degree of saturation in root zone
sm['wet_above_fc_rz']=(sm.sm_rz-sm.rz_fc)/(sm.rz_phi-sm.rz_fc).clip(lower=0.02)
sm['sat_deep']=sm.sm4/sm.phi_sub; sm['wet_above_fc_deep']=(sm.sm4-sm.fc_sub)/(sm.phi_sub-sm.fc_sub).clip(lower=0.02)
sm['sm_rz_rel']=sm.groupby('SITE_ID').sm_rz.transform(lambda x:(x-x.min())/(x.max()-x.min()+1e-9))
# --- WAD2M (matched month if <=2020 else calendar-month climatology)
w=pd.read_csv('/home/claude/wad2m/site_wad2m_monthly.csv')[['SITE_ID','Year','month','Fw']]; wc=pd.read_csv('/home/claude/wad2m/site_wad2m_monthclim.csv')
# --- monthly flux (same construction as site classes)
nf=pd.read_csv('/home/claude/fx/neon_month_sign.csv')[['SITE_ID','Year','month','g','EcoType']].assign(method='GF')
e=pd.read_csv('/home/claude/ec/ec_monthly.csv'); e=e[e.month_observed_at_site&(e.f_obs>=0.10)][['SITE_ID','Year','month','g']].assign(method='EC')
e=e.merge(pd.read_csv('/home/claude/ec/ec_sites.csv')[['SITE_ID','EcoType']],on='SITE_ID')
y=pd.concat([nf,e]); y['days']=pd.to_datetime(dict(year=y.Year,month=y.month,day=1)).dt.days_in_month; y['flux']=y.g*1000/y.days
M=y.merge(sm.drop(columns=['time']),on=['SITE_ID','Year','month'],how='left').merge(w,on=['SITE_ID','Year','month'],how='left').merge(wc,on=['SITE_ID','month'],how='left')
M['Fw_m']=M.Fw.fillna(M.Fw_clim)
M=M.merge(pd.read_csv('site_classes.csv')[['SITE_ID','cls']],on='SITE_ID')
M.to_csv('monthly_flux_wetness.csv',index=False)
print('site-months',len(M),'with soil moisture',M.sm_rz.notna().sum(),'sites',M[M.sm_rz.notna()].SITE_ID.nunique(),'with WAD2M',M.Fw_m.notna().sum())
