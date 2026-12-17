import csv,sys,statistics as st
from collections import defaultdict,Counter
N=sys.argv[1]
low=['ABBY','BLAN','BONA','JERC','LENO','NIWO','PUUM','RMNP','TALL','TOOL','WREF','YELL']
cells=defaultdict(set); months=defaultdict(set); ym=defaultdict(set); n=Counter(); hours=defaultdict(set)
with open(f"{N}/30min_ch4_model_data.csv") as fh:
    for r in csv.DictReader(fh):
        s=r['SITE_ID']; m=int(r['month']); h=float(r['hour_num']); n[s]+=1
        cells[s].add((m,h)); months[s].add(m); ym[s].add(r['YearMon']); hours[s].add(h)
oob={r['SITE_ID']:r for r in csv.DictReader(open(f"{N}/NEON_ERA5_rf_oob_sign_accuracy_by_site.csv"))}
ss=defaultdict(Counter)
for r in csv.DictReader(open(f"{N}/NEON_ERA5_rf_sign_sensitivity.csv")): ss[r['SITE_ID']][r['sign_category']]+=1
fs=defaultdict(dict)
for r in csv.DictReader(open(f"{N}/NEON_daily_fill_source_by_site.csv")): fs[r['SITE_ID']][r['fill_source']]=float(r['pct_halfhour_slots'])
rows=[]
for s in sorted(n):
    rows.append(dict(site=s,low=s in low,n_obs=n[s],model='site RF' if n[s]>=50 else 'population RF',months=len(months[s]),yearmonths=len(ym[s]),
      hours=len(hours[s]),mh_cells=len(cells[s]),mh_pct=round(100*len(cells[s])/576,1),
      oob_sign=round(float(oob[s]['sign_accuracy_30min']),2) if s in oob else None, oob_r=round(float(oob[s]['oob_r_site']),2) if s in oob else None,
      stable=ss[s].get('Stable source',0)+ss[s].get('Stable sink',0), uncertain=ss[s].get('Probable source (uncertain)',0)+ss[s].get('Probable sink (uncertain)',0),
      lut_smh=round(fs[s].get('site_month_hour_lookup',0),1), lut_coarse=round(sum(v for k,v in fs[s].items() if k not in('observed','site_month_hour_lookup')),1)))
w=csv.DictWriter(open('/tmp/gapfill_sufficiency.csv','w'),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows:
    if r['low']: print(r)
other=[r for r in rows if not r['low']]
print("OTHER 35 medians: n_obs",st.median(r['n_obs'] for r in other),"months",st.median(r['months'] for r in other),"mh_pct",st.median(r['mh_pct'] for r in other),"oob_sign",st.median(r['oob_sign'] for r in other if r['oob_sign']),"oob_r",st.median(r['oob_r'] for r in other if r['oob_r']))
