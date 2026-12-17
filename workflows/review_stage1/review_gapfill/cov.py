import csv,sys,datetime as dt
from collections import Counter,defaultdict
N=sys.argv[1]
obs=Counter(); ym=Counter(); eco={}
with open(f"{N}/30min_ch4_model_data.csv") as fh:
    for r in csv.DictReader(fh):
        s=r['SITE_ID']; t=r['time.rounded'][:7]; obs[(s,r['season'])]+=1; ym[(s,t)]+=1; eco[s]=r.get('EcoType','')
# expected half-hours per season in Aug 2021-Aug 2026
def season(m): return 'Winter' if m in (12,1,2) else 'Spring' if m in (3,4,5) else 'Summer' if m in (6,7,8) else 'Autumn'
exp=Counter(); d=dt.date(2021,8,1)
while d<=dt.date(2026,8,31): exp[season(d.month)]+=48; d+=dt.timedelta(1)
sites=sorted({s for s,_ in obs}); S=['Winter','Spring','Summer','Autumn']
w=csv.writer(open('/tmp/coverage_site_season.csv','w')); w.writerow(['SITE_ID','EcoType']+[f'{x}_pct' for x in S]+['all_pct'])
tot=sum(exp.values()); rows=[]
for s in sites:
    v=[100*obs[(s,x)]/exp[x] for x in S]; a=100*sum(obs[(s,x)] for x in S)/tot; rows.append((s,v,a)); w.writerow([s,eco[s]]+[round(x,2) for x in v]+[round(a,2)])
import statistics as st
print("Network median % of half-hours observed by season:",{x:round(st.median(r[1][i] for r in rows),2) for i,x in enumerate(S)})
print("Network total by season (obs half-hours):",{x:sum(obs[(s,x)] for s in sites) for x in S})
print("Sites with <0.5% winter coverage:",[r[0] for r in rows if r[1][0]<0.5])
# sites with data per year-month
w2=csv.writer(open('/tmp/coverage_site_yearmonth.csv','w')); w2.writerow(['SITE_ID','YearMonth','n_obs_halfhours'])
for (s,t),n in sorted(ym.items()): w2.writerow([s,t,n])
nsites=Counter(t for (s,t) in ym)
print("sites with any data per year (max over months):",{y:max(v for k,v in nsites.items() if k.startswith(str(y))) for y in range(2021,2027)})
print("months with < 20 sites:",sorted(k for k,v in nsites.items() if v<20)[:30])
