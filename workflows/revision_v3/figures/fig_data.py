"""
figures/fig_data.py -- day, hour and month tables behind Figs 1 and 2, and the Fig. 1 numbers quoted in the Results.
Rebuilt from the pinned half-hourly inputs (replaces review_stage1/daily/alldays.py, fig1_switching/an.py and
diel_seasonal/prep_total.py + stats_total.py, which read files from an old cloud workspace).
  Observed GF day:  >= 6 measured half-hours of total flux (GF_30MIN).  Observed EC day: >= 50% of half-hours
  (EC_DIR/ec_daily_observed.csv.gz). Site class, ecosystem type and method from OUT/site_departures.csv.
  Hour / month tables: share of source half-hours and median flux per site x hour (or month), cells with >= 20 half-hours.
Writes OUT/figdata/: days.csv.gz, site_daystats.csv, site_hour.csv, site_month.csv, fig1_numbers.csv.
"""
import os, glob, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
OUT = os.environ.get('OUT', 'revision_v3'); D = os.path.join(OUT, 'figdata'); os.makedirs(D, exist_ok=True)
S = pd.read_csv(f'{OUT}/site_departures.csv', index_col='SITE_ID')
gf = pd.read_csv(os.environ['GF_30MIN'], usecols=['SITE_ID', 'lst', 'CH4_total_mgC_30min']).rename(columns={'CH4_total_mgC_30min': 'f'})
gf = gf[gf.SITE_ID.isin(S.index)].dropna(subset=['f']); gf['lst'] = pd.to_datetime(gf.lst, format='mixed')
# ---- days ----
gd = gf.assign(day=gf.lst.dt.floor('D')).groupby(['SITE_ID', 'day']).agg(n_obs=('f', 'size'), flux=('f', 'mean')).reset_index()
gd = gd[gd.n_obs >= 6].assign(method='GF')
ed = pd.read_csv(os.environ['EC_DAILY'], usecols=['SITE_ID', 'day', 'n_obs', 'flux', 'frac_obs'])
ed = ed[(ed.frac_obs >= 0.5) & ed.flux.notna() & ed.SITE_ID.isin(S.index)].drop(columns='frac_obs').assign(method='EC')
ed['day'] = pd.to_datetime(ed.day)
d = pd.concat([gd, ed], ignore_index=True); d['src'] = d.flux > 0          # flux: mean per-30-min rate (mg C)
d.to_csv(f'{D}/days.csv.gz', index=False)
g = d.groupby('SITE_ID').agg(n=('flux', 'size'), p=('src', 'mean'), dmean=('flux', 'mean'),
                             mS=('flux', lambda x: x[x > 0].mean()), mK=('flux', lambda x: x[x <= 0].mean()))
g = g.join(S[['cls', 'EcoType', 'method', 'flux']])
g.to_csv(f'{D}/site_daystats.csv')
# ---- year-to-year persistence of the source-day share (ICC across site-years with >= 30 observed days) ----
d['Year'] = d.day.dt.year
y = d.groupby(['SITE_ID', 'Year']).agg(n=('src', 'size'), p=('src', 'mean')).reset_index(); y = y[y.n >= 30]
multi = y.groupby('SITE_ID').filter(lambda x: len(x) >= 2); gm = multi.groupby('SITE_ID').p
icc = gm.mean().var() / (gm.mean().var() + gm.var().mean())
auc = lambda a, b: mannwhitneyu(a, b).statistic / len(a) / len(b)
src_sites, snk_sites = g[g.flux > 0], g[g.flux <= 0]
strong, weak = g[g.cls.str.startswith('strong')], g[g.cls.str.startswith('weak')]
N = pd.DataFrame([
    dict(quantity='sites with observed days', value=len(g)),
    dict(quantity='sites that were a source on every observed day', value=int((g.p == 1).sum())),
    dict(quantity='sites that were a sink on every observed day', value=int((g.p == 0).sum())),
    dict(quantity='ICC of source-day share across site-years', value=icc),
    dict(quantity='site-years (>= 30 observed days, sites with >= 2 years)', value=len(multi)),
    dict(quantity='AUC source-day share, source vs sink sites', value=auc(src_sites.p, snk_sites.p)),
    dict(quantity='AUC day flux size, strong vs weak sites', value=auc((strong.mS - strong.mK), (weak.mS - weak.mK))),
    dict(quantity='largest number of observed days shown per site in Fig. 1a', value=120),
] + [dict(quantity=f'share of sites, {c}', value=(S.cls == c).mean()) for c in ['strong sink', 'weak sink', 'weak source', 'strong source']])
N.to_csv(f'{D}/fig1_numbers.csv', index=False); print(N.round(3).to_string(index=False))
# ---- hour and month tables (half-hours) ----
ec = pd.concat([pd.read_csv(f, usecols=['SITE_ID', 'lst', 'FCH4_mgC_30min']).rename(columns={'FCH4_mgC_30min': 'f'})
                for f in sorted(glob.glob(os.path.join(os.environ['EC_DIR'], '*.csv.gz'))) if not f.endswith('ec_daily_observed.csv.gz')])
ec = ec[ec.SITE_ID.isin(S.index)].dropna(subset=['f']); ec['lst'] = pd.to_datetime(ec.lst, format='mixed')
h = pd.concat([gf, ec], ignore_index=True)
h['nmol'] = h.f * 1e6 / (12.011 * 1800); h['hour'] = h.lst.dt.hour; h['month'] = h.lst.dt.month; h['src'] = h.f > 0
h = h.merge(S[['cls', 'method']], left_on='SITE_ID', right_index=True)
for key in ['hour', 'month']:
    t = h.groupby(['SITE_ID', 'cls', 'method', key]).agg(n=('src', 'size'), p=('src', 'mean'), med=('nmol', 'median')).reset_index()
    t[t.n >= 20].to_csv(f'{D}/site_{key}.csv', index=False)
print('days', len(d), '| hour rows', len(pd.read_csv(f'{D}/site_hour.csv')), '| month rows', len(pd.read_csv(f'{D}/site_month.csv')))
