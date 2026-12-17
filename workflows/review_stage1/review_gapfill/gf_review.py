import csv,sys,math,statistics as st
from collections import defaultdict,Counter
N=sys.argv[1]
rd=lambda f: list(csv.DictReader(open(f"{N}/{f}")))
# classes
lut={r['SITE_ID']:r for r in rd('NEON_scale_annual_budget_summary.csv')}
era={r['SITE_ID']:r for r in rd('NEON_ERA5_gapfilled_mean_annual_budget.csv')}
sites=sorted(era)
conf=Counter((lut[s]['behavior_annual_scaled'],era[s]['era5_annual_behavior']) for s in sites if s in lut)
print("CONFUSION (LUT daily-scaled rows x ERA5 cols)")
lv=['Weak-sink','Fluctuating','Weak-source']
print('LUT\\ERA5',lv); [print(a,[conf[(a,b)] for b in lv]) for a in lv]
print("agree",sum(conf[(a,a)] for a in lv),"of",len(sites))
# sign of mean budgets agree?
sg=lambda x: 1 if x>0 else -1
agree_sign=sum(sg(float(lut[s]['flux_scaled_daily_annual_gC_m2_yr']))==sg(float(era[s]['mean_era5_gapfilled_annual_budget_gC_m2_yr'])) for s in sites)
print("mean-budget sign agrees",agree_sign,"of",len(sites))
# coverage by site from ERA5 by-year
yr=rd('NEON_ERA5_gapfilled_annual_budget_by_year.csv')
cov=defaultdict(list)
for r in yr: cov[r['SITE_ID']].append((int(r['Year']),float(r['observed_coverage']),float(r['annual_budget_gC_m2_yr']),int(r['n_observed'])))
# break-even additive offset: mean flux nmol CH4 m-2 s-1
g2nmol=lambda g: g/12.011*1e9/(365.25*86400)
rows=[]
for s in sites:
    m=float(era[s]['mean_era5_gapfilled_annual_budget_gC_m2_yr']); ys=[c[2] for c in cov[s]]
    n=len(ys); sd=st.stdev(ys) if n>1 else float('nan'); se=sd/math.sqrt(n)
    t={2:12.71,3:4.30,4:3.18,5:2.78,6:2.57,7:2.45}.get(n,2.0)
    lo,hi=m-t*se,m+t*se
    obs=sum(c[3] for c in cov[s]); tot=sum(1 for _ in cov[s])
    rows.append(dict(site=s,era5_class=era[s]['era5_annual_behavior'],lut_class=lut.get(s,{}).get('behavior_annual_scaled',''),
      mean_gC=m,breakeven_nmol=g2nmol(m),n_years=n,ci_lo=lo,ci_hi=hi,ci_excludes0=(lo>0 or hi<0),
      obs_cov_pct=100*st.mean(c[1] for c in cov[s]),n_obs=obs))
w=csv.DictWriter(open('/tmp/gf_site_table.csv','w'),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("\nOBS COVERAGE % of all half-hours: median",round(st.median(r['obs_cov_pct'] for r in rows),2),"range",round(min(r['obs_cov_pct'] for r in rows),2),round(max(r['obs_cov_pct'] for r in rows),2))
print("sites <1% coverage:",[r['site'] for r in rows if r['obs_cov_pct']<1])
print("\nCI across years excludes 0:",sum(r['ci_excludes0'] for r in rows),"of",len(rows))
print(Counter((r['era5_class'], 'sig' if r['ci_excludes0'] else 'ns') for r in rows))
be=sorted(abs(r['breakeven_nmol']) for r in rows)
print("\n|break-even offset| nmol CH4 m-2 s-1: median",round(st.median(be),3),"quartiles",[round(be[len(be)//4],3),round(be[3*len(be)//4],3)],"min",round(be[0],4),"max",round(be[-1],2))
for k in [0.05,0.1,0.25,0.5,1.0,2.0]:
    fl=[r['site'] for r in rows if abs(r['breakeven_nmol'])<k]
    print(f"offset {k}: sites whose sign can flip = {len(fl)}")
# sign_category from step 06 per site-year
ss=rd('NEON_ERA5_rf_sign_sensitivity.csv'); print("\nstep06 site-year sign categories:",Counter(r['sign_category'] for r in ss))
