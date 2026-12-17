"""06_check_numbers.py: check the numbers quoted in the Manuscript v3 tab against this folder's outputs.
Each check = (text claim, value computed here, value in the text, tolerance). Prints PASS/FAIL.
Numbers carried over from v2 that these outputs cannot recompute are listed separately as NOT RECHECKED.
"""
import os, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
OUT = os.environ.get('OUT', 'revision_v3'); F3 = os.environ['FIG3_LONG']
S = pd.read_csv(f'{OUT}/site_departures_indexed.csv', index_col='SITE_ID'); O = pd.read_csv(f'{OUT}/sitemonth_observed.csv')
R = pd.read_csv(f'{OUT}/where_spearman.csv'); T = pd.read_csv(f'{OUT}/where_terciles.csv'); WM = pd.read_csv(f'{OUT}/where_model.csv')
WS = pd.read_csv(f'{OUT}/when_site_share_above.csv'); MO = pd.read_csv(f'{OUT}/when_by_month.csv'); PC = pd.read_csv(f'{OUT}/when_paired_contrasts.csv')
MM = pd.read_csv(f'{OUT}/when_mixed_model.csv'); G = pd.read_csv(f'{OUT}/gf_offset_sensitivity.csv')
SC = pd.read_csv(f'{OUT}/thought_experiment_scenarios.csv').set_index('scenario').Tg_CH4_yr
SL = pd.read_csv(f'{OUT}/thought_experiment_scales.csv').set_index('quantity').value
U = pd.read_csv(f'{OUT}/thought_experiment_uniform.csv').set_index('departure').Tg_CH4_yr_if_uniform
f3 = pd.read_csv(F3)
PL = pd.read_csv(f'{OUT}/mechanism_planned.csv'); DWS = pd.read_csv(f'{OUT}/dynamic_wetness_tests_site.csv')
DM = pd.read_csv(f'{OUT}/dynamic_wetness_tests_month.csv'); TQ = pd.read_csv(f'{OUT}/dynamic_wetness_text_quantities.csv').set_index('quantity').value
pl = lambda t, c='coef': PL[(PL.scale == 'rank') & (PL.term == t)][c].iloc[0]
dws = lambda t, c='coef': DWS[(DWS.wetness_measure == 'dynamic wetness index') & (DWS.term == t)][c].iloc[0]
dm = lambda t, c='coef': DM[(DM.model == 'random intercept per site') & (DM.term == t)][c].iloc[0]
tq = lambda q: TQ[q]
VD = pd.read_csv(f'{OUT}/variance_decomposition.csv').set_index('quantity').value
GT = pd.read_csv(f'{OUT}/greenness_timing_summary.csv').set_index('quantity').value
WH = pd.read_csv(f'{OUT}/weighted_hierarchical_tests.csv')
WT = pd.read_csv(f'{OUT}/within_site_and_matching_tests.csv'); MS = pd.read_csv(f'{OUT}/matched_summary.csv').set_index('quantity').value
wt = lambda t, c='effect': WT[WT.term.str.startswith(t)][c].iloc[0]
CB = pd.read_csv(f'{OUT}/class_based_global.csv').set_index('scenario'); DV = pd.read_csv(f'{OUT}/dry_site_vegetation.csv').set_index('variable')
DS = pd.read_csv(f'{OUT}/dry_site_screen.csv'); DW = pd.read_csv(f'{OUT}/dry_vs_wet_within_site.csv')
dw = lambda sites, t, c='coef': DW[(DW.sites == sites) & (DW.term == t)][c].iloc[0]
wh = lambda m, t, c='coef': WH[WH.model.str.startswith(m) & (WH.term == t)][c].iloc[0]
r = lambda sub, v, c='rho': R[(R.subset == sub) & (R.variable == v)][c].iloc[0]
mm = lambda t, c='coef': MM[(MM.subset == 'All') & (MM.term == t)][c].iloc[0]
g = lambda off, c: G[G.offset == off][c].iloc[0]
ch = f3[(f3.source_row == 'Chambers') & f3.rec.str.startswith('smud')].drop_duplicates('rec')
pm = f3[f3.source_row == 'Process model'].drop_duplicates('rec')
q1, q3 = ch.flux.quantile([.25, .75]); ws_ = S[S.cls == 'weak sink']
gfd, ecd = S[S.method == 'GF'].departure, S[S.method == 'EC'].departure
C = [
 ('weak-source sites', (S.cls == 'weak source').sum(), 35, 0), ('weak-sink sites', (S.cls == 'weak sink').sum(), 9, 0),
 ('strong-source sites', (S.cls == 'strong source').sum(), 20, 0), ('strong-sink sites', (S.cls == 'strong sink').sum(), 7, 0),
 ('MeMo classes min', pm.flux.min(), -1.24, 0.005), ('MeMo classes max', pm.flux.max(), -0.22, 0.005),
 ('median site flux', S.flux.median(), 2.2, 0.05),
 ('sites above MeMo', (S.departure > 0).sum(), 63, 0), ('share above (%)', 100 * (S.departure > 0).mean(), 89, 0.5),
 ('median departure', S.departure.median(), 2.73, 0.005), ('median dep weak sink', ws_.departure.median(), 0.34, 0.005),
 ('median dep weak source', S[S.cls == 'weak source'].departure.median(), 2.69, 0.005),
 ('median dep strong source', S[S.cls == 'strong source'].departure.median(), 10.11, 0.005),
 ('median dep strong sink', S[S.cls == 'strong sink'].departure.median(), -1.24, 0.005),
 ('forest share above (%)', 100 * (S[S.EcoType == 'Forest'].departure > 0).mean(), 82, 0.5),
 ('grassland share above (%)', 100 * (S[S.EcoType == 'Grassland'].departure > 0).mean(), 100, 0.5),
 ('shrubland share above (%)', 100 * (S[S.EcoType == 'Shrubland'].departure > 0).mean(), 92, 0.5),
 ('wet cover rho', r('All', 'wet_land_1km'), 0.45, 0.005), ('all towers northern hemisphere', int((S.lat > 0).all()), 1, 0),
 ('planned W coef', pl('W'), 0.46, 0.005), ('planned W lo', pl('W', 'lo'), 0.21, 0.005), ('planned W hi', pl('W', 'hi'), 0.71, 0.005),
 ('planned W Holm p', pl('W', 'p_holm'), 0.001, 0.0005), ('planned n', pl('W', 'n'), 67, 0),
 ('planned V coef', pl('V'), 0.18, 0.005), ('planned V lo', pl('V', 'lo'), -0.03, 0.005), ('planned V hi', pl('V', 'hi'), 0.40, 0.005),
 ('planned WxV coef', pl('W:V'), 0.64, 0.005), ('planned WxV lo', pl('W:V', 'lo'), -0.16, 0.005), ('planned WxV hi', pl('W:V', 'hi'), 1.45, 0.005),
 ('planned V Holm p', pl('V', 'p_holm'), 0.19, 0.005), ('planned WxV Holm p', pl('W:V', 'p_holm'), 0.19, 0.005), ('planned R2 (%)', 100 * pl('W', 'R2'), 28, 0.5),
 ('wet cover median dep', S[S.wet_land_1km > 0].departure.median(), 4.27, 0.005), ('wet cover n', (S.wet_land_1km > 0).sum(), 45, 0),
 ('wet cover share above (%)', 100 * (S[S.wet_land_1km > 0].departure > 0).mean(), 96, 0.5),
 ('no wet cover median dep', S[S.wet_land_1km == 0].departure.median(), 0.91, 0.005), ('no wet cover share above (%)', 100 * (S[S.wet_land_1km == 0].departure > 0).mean(), 77, 0.5),
 ('dynamic index site coef', dws('wetness'), 0.24, 0.005), ('lo', dws('wetness', 'lo'), -0.08, 0.005), ('hi', dws('wetness', 'hi'), 0.55, 0.005),
 ('water table rho', r('All', 'neg_wtd'), 0.27, 0.005), ('root reach rho', r('All', 'reach'), 0.33, 0.005),
 ('observed site-months', len(O), 2520, 0), ('observed towers', O.SITE_ID.nunique(), 68, 0),
 ('months above (%)', 100 * (O.departure > 0).mean(), 82, 0.5), ('median site share', WS.share_above.median(), 0.83, 0.005),
 ('sites above every month', (WS.share_above == 1).sum(), 12, 0), ('sites above < half', (WS.share_above < .5).sum(), 11, 0),
 ('share strong sink', WS[WS.cls == 'strong sink'].share_above.median(), 0.40, 0.005), ('share weak sink', WS[WS.cls == 'weak sink'].share_above.median(), 0.60, 0.005),
 ('share weak source', WS[WS.cls == 'weak source'].share_above.median(), 0.83, 0.005), ('share strong source', WS[WS.cls == 'strong source'].share_above.median(), 0.96, 0.005),
 ('EC monthly min (%)', 100 * MO[MO.method == 'EC'].share_above.min(), 84, 0.5), ('EC monthly max (%)', 100 * MO[MO.method == 'EC'].share_above.max(), 93, 0.5),
 ('GF monthly min (%)', 100 * MO[MO.method == 'GF'].share_above.min(), 65, 0.5), ('GF monthly max (%)', 100 * MO[MO.method == 'GF'].share_above.max(), 83, 0.5),
 ('ICC (%)', 100 * tq('between-site share of variance (mixed model)'), 42, 0.5), ('tower soil moisture share (%)', 100 * tq('share of modelled site-months with tower soil moisture'), 65, 0.5),
 ('wetness between', dm('site-mean wetness (between sites)'), 0.35, 0.005), ('lo', dm('site-mean wetness (between sites)', 'lo'), 0.02, 0.005), ('hi', dm('site-mean wetness (between sites)', 'hi'), 0.68, 0.005),
 ('wetter', dm('wetter than usual (within site)'), 0.14, 0.005), ('lo', dm('wetter than usual (within site)', 'lo'), 0.09, 0.005), ('hi', dm('wetter than usual (within site)', 'hi'), 0.20, 0.005),
 ('warmer', dm('warmer than usual'), 0.26, 0.005), ('lo', dm('warmer than usual', 'lo'), 0.16, 0.005), ('hi', dm('warmer than usual', 'hi'), 0.36, 0.005),
 ('greener', dm('greener than usual'), -0.26, 0.005), ('lo', dm('greener than usual', 'lo'), -0.35, 0.005), ('hi', dm('greener than usual', 'hi'), -0.16, 0.005),
 ('greenness-temperature r', tq('within-site correlation of greenness and temperature anomalies'), 0.83, 0.005),
 ('greener, wet root zone', tq('greenness effect, root zone above field capacity'), -0.08, 0.005), ('greener, dry root zone', tq('greenness effect, root zone below field capacity'), -0.32, 0.005),
 ('interaction', tq('greenness x wet root zone interaction'), 0.25, 0.005), ('interaction p < 0.001', int(tq('interaction p (random intercept)') < 0.001), 1, 0),
 ('bootstrap lo', tq('interaction site-bootstrap 2.5%'), -0.08, 0.005), ('bootstrap hi', tq('interaction site-bootstrap 97.5%'), 0.52, 0.005),
 ('between share no drivers (%)', 100 * VD['between-site share of variance (no drivers)'], 43, 0.5), ('within share (%)', 100 * VD['within-site share of variance (no drivers)'], 57, 0.5),
 ('wet cover share of between (%)', 100 * VD['between-site variance added by wet cover within 1 km'], 19, 0.5), ('method share of between (%)', 100 * VD['between-site variance explained by method'], 2, 0.5),
 ('within explained (%)', 100 * VD['within-site variance explained by wetness, greenness and temperature anomalies'], 2, 0.5),
 ('unexplained between (%)', 100 * VD['unexplained share of total, between sites'], 34, 0.5), ('unexplained within (%)', 100 * VD['unexplained share of total, within sites'], 56, 0.5),
 ('unexplained total about 90 (%)', 100 * (VD['unexplained share of total, between sites'] + VD['unexplained share of total, within sites']), 90, 1),
 ('out-of-site R2 max (%)', 100 * max(GT['out-of-site R2, wetness + temperature'], GT['out-of-site R2, + greenness']), 0.1, 0.05),
 ('peak within 1 month min (%)', 100 * GT['peak month within 1 month, B (share)'], 33, 0.5), ('peak within 1 month max (%)', 100 * GT['peak month within 1 month, A (share)'], 39, 0.5),
 ('timing sites', GT['sites with >= 8 calendar months'], 51, 0),
 ('forest greenness', GT['greenness coefficient, Forest (n sites 37)'], -0.43, 0.005), ('lo', GT['  95% CI low, Forest'], -0.73, 0.005), ('hi', GT['  95% CI high, Forest'], -0.13, 0.005),
 ('grass greenness', GT['greenness coefficient, Grassland (n sites 19)'], 0.04, 0.005), ('lo', GT['  95% CI low, Grassland'], -0.39, 0.005), ('hi', GT['  95% CI high, Grassland'], 0.47, 0.005),
 ('shrub greenness', GT['greenness coefficient, Shrubland (n sites 8)'], -0.03, 0.005), ('lo', GT['  95% CI low, Shrubland'], -0.32, 0.005), ('hi', GT['  95% CI high, Shrubland'], 0.26, 0.005),
 ('RE meta W', wh('random-effects', 'wetness'), 2.07, 0.005), ('lo', wh('random-effects', 'wetness', 'lo'), 0.98, 0.005), ('hi', wh('random-effects', 'wetness', 'hi'), 3.17, 0.005),
 ('RE meta W Holm p', wh('random-effects', 'wetness', 'p_holm'), 0.001, 0.0005), ('RE meta sites', wh('random-effects', 'wetness', 'n_sites'), 63, 0),
 ('mixed W', wh('mixed', 'wetness'), 2.05, 0.005), ('lo', wh('mixed', 'wetness', 'lo'), 0.91, 0.005), ('hi', wh('mixed', 'wetness', 'hi'), 3.19, 0.005),
 ('mixed W Holm p', wh('mixed', 'wetness', 'p_holm'), 0.001, 0.0005),
 ('min Holm p veg/int (RE, mixed)', min(wh(m, t, 'p_holm') for m in ['random-effects', 'mixed'] for t in ['vegetation', 'wetness x vegetation']), 0.38, 0.005),
 ('wetter year', wt('wetter year'), 0.10, 0.005), ('lo', wt('wetter year', 'lo'), 0.04, 0.005), ('hi', wt('wetter year', 'hi'), 0.16, 0.005),
 ('wetter year p', wt('wetter year', 'p'), 0.002, 0.0005), ('site-years', wt('wetter year', 'n'), 218, 0), ('year sites', wt('wetter year', 'n_sites'), 49, 0),
 ('warmer year', wt('warmer year'), -0.03, 0.005), ('lo', wt('warmer year', 'lo'), -0.12, 0.005), ('hi', wt('warmer year', 'hi'), 0.06, 0.005),
 ('EC rain', wt('flux after minus before rain, eddy'), 0.18, 0.005), ('lo', wt('flux after minus before rain, eddy', 'lo'), -1.21, 0.005), ('hi', wt('flux after minus before rain, eddy', 'hi'), 1.57, 0.005),
 ('EC events', wt('flux after minus before rain, eddy', 'n'), 85, 0), ('EC event towers', wt('flux after minus before rain, eddy', 'n_sites'), 18, 0),
 ('GF rain', wt('flux after minus before rain, gradient'), -1.87, 0.005), ('GF events', wt('flux after minus before rain, gradient', 'n'), 27, 0), ('GF event towers', wt('flux after minus before rain, gradient', 'n_sites'), 9, 0),
 ('matched pairs', MS['pairs'], 43, 0), ('pairs on method', MS['pairs matched on method too'], 28, 0), ('dry matches', MS['distinct dry sites used'], 14, 0),
 ('max |SMD| after', max(abs(MS[f'standardised difference {c}, after matching']) for c in ['MAT', 'lMAP', 'prod']), 0.13, 0.005),
 ('pairs wet higher (%)', 100 * MS['share of pairs with wet site departing more'], 72, 0.5), ('median pair diff', MS['median paired difference (wet minus dry, mg C m-2 d-1)'], 3.47, 0.005),
 ('pair p < 0.001', int(MS['Wilcoxon p'] < 0.001), 1, 0),
 ('scaling rho', wt('departure vs wet-cover'), 0.33, 0.005), ('scaling p', wt('departure vs wet-cover', 'p'), 0.03, 0.005),
 ('LOO min', wt('wetness coefficient, leave one site out (min)'), 0.42, 0.005), ('LOO max', wt('wetness coefficient, leave one site out (max)'), 0.51, 0.005),
 ('LOO worst Holm p', wt('wetness coefficient, leave one site out (min)', 'p'), 0.003, 0.0005),
 ('no shrub p', wt('wetness coefficient without Shrubland', 'p'), 0.007, 0.0005), ('no grass p', wt('wetness coefficient without Grassland', 'p'), 0.012, 0.0005),
 ('no forest coef', wt('wetness coefficient without Forest'), 0.49, 0.005), ('no forest p', wt('wetness coefficient without Forest', 'p'), 0.15, 0.005), ('no forest n', wt('wetness coefficient without Forest', 'n'), 31, 0),
 ('boot wet lo', wt('median departure, wet cover', 'lo'), 2.71, 0.005), ('boot wet hi', wt('median departure, wet cover', 'hi'), 5.99, 0.005),
 ('boot dry lo', wt('median departure, no wet cover', 'lo'), 0.58, 0.005), ('boot dry hi', wt('median departure, no wet cover', 'hi'), 2.21, 0.005),
 ('class net everywhere', CB.loc['class medians everywhere', 'net'], 53.9, 0.05), ('lo', CB.loc['class medians everywhere', 'net_lo'], 28.0, 0.05), ('hi', CB.loc['class medians everywhere', 'net_hi'], 99.9, 0.05),
 ('class net AOA', CB.loc['class medians inside the area of applicability only', 'net'], 34.6, 0.05), ('lo', CB.loc['class medians inside the area of applicability only', 'net_lo'], 14.2, 0.05), ('hi', CB.loc['class medians inside the area of applicability only', 'net_hi'], 70.1, 0.05),
 ('dry-class offset', CB.loc['class medians everywhere', 'offset_from_no_wet_cover_class'], 27.5, 0.05), ('total offset', CB.loc['class medians everywhere', 'offset'], 90.7, 0.05),
 ('dry LAI rho', DV.loc['LAI_peak', 'rho'], -0.06, 0.005), ('dry LAI n', DV.loc['LAI_peak', 'n'], 24, 0), ('dry GPP rho', DV.loc['GPP_gC', 'rho'], -0.18, 0.005), ('dry ET rho', DV.loc['ET_mm', 'rho'], -0.26, 0.005),
 ('dry screen variables', int(DS.rho.notna().sum()), 25, 0), ('dry screen max |rho|', DS.rho.abs().max(), 0.28, 0.005), ('dry screen min Holm p', DS.p_holm.min(), 1, 0.0005),
 ('dry wetter', dw('sites without wet cover', 'wetter than usual'), -0.03, 0.005), ('lo', dw('sites without wet cover', 'wetter than usual', 'lo'), -0.20, 0.005), ('hi', dw('sites without wet cover', 'wetter than usual', 'hi'), 0.13, 0.005),
 ('wet wetter', dw('sites with wet cover', 'wetter than usual'), 0.21, 0.005), ('lo', dw('sites with wet cover', 'wetter than usual', 'lo'), 0.14, 0.005), ('hi', dw('sites with wet cover', 'wetter than usual', 'hi'), 0.28, 0.005),
 ('dry warmer', dw('sites without wet cover', 'warmer than usual'), 0.24, 0.005), ('lo', dw('sites without wet cover', 'warmer than usual', 'lo'), 0.01, 0.005), ('hi', dw('sites without wet cover', 'warmer than usual', 'hi'), 0.47, 0.005),
 ('wet warmer', dw('sites with wet cover', 'warmer than usual'), 0.21, 0.005), ('lo', dw('sites with wet cover', 'warmer than usual', 'lo'), 0.03, 0.005), ('hi', dw('sites with wet cover', 'warmer than usual', 'hi'), 0.38, 0.005),
 ('ERA5-only sites', tq('sites using ERA5-Land only'), 17, 0),
 ('leaf-on diff', PC.median_diff[0], 0.36, 0.005), ('leaf-on sites', PC.sites[0], 58, 0), ('leaf-on p', PC.p_wilcoxon[0], 0.25, 0.005),
 ('frozen diff', PC.median_diff[1], -0.53, 0.005), ('frozen sites', PC.sites[1], 35, 0), ('frozen p', PC.p_wilcoxon[1], 0.33, 0.005),
 ('GF median dep', gfd.median(), 2.52, 0.005), ('EC median dep', ecd.median(), 3.12, 0.005), ('GF vs EC p', mannwhitneyu(gfd, ecd).pvalue, 0.30, 0.005),
 ('offset -1 share (%)', 100 * g(-1, 'share_sites_above_all'), 79, 0.5), ('offset -2 share (%)', 100 * g(-2, 'share_sites_above_all'), 70, 0.5),
 ('offset to centre GF', -gfd.median(), -2.5, 0.05),
 ('wet rho min over offsets', G.rho_wetland_all.min(), 0.37, 0.005), ('wet rho max', G.rho_wetland_all.max(), 0.53, 0.005),
 ('veg rho min over offsets', G.rho_veg_weak.min(), 0.14, 0.005), ('veg rho max', G.rho_veg_weak.max(), 0.40, 0.005),
 ('upland area', SL['Upland area (million km2)'], 92.6, 0.05), ('soil sink', SC['Soil sink alone (MeMo)'], -36.8, 0.05),
 ('Tg per unit', SL['Tg CH4 yr-1 per 1 mg C m-2 d-1 uniform departure'], 45.1, 0.05),
 ('uniform cancel', SL['Uniform departure that cancels the soil sink (mg C m-2 d-1)'], 0.8, 0.05),
 ('weak-sink uniform Tg', U['Median measured departure, weak-sink sites'], 15, 0.5),
 ('no-wet median', SL['Median measured departure, sites with no mapped wet cover'], 0.91, 0.005), ('no-wet n', SL['Sites with no mapped wet cover (n)'], 26, 0),
 ('no-wet uniform Tg', U['Median measured departure, sites with no mapped wet cover'], 41, 0.5), ('all-sites uniform Tg', U['Median measured departure, all 71 sites'], 123, 0.5),
 ('scenario everywhere', SC['Both terms everywhere (earlier Table 1)'], 52.9, 0.05), ('scenario AOA', SC['Both terms only inside the AOA'], 13.4, 0.05),
 ('scenario NEON AOA', SC['Both terms only inside the NEON-only AOA'], -14.3, 0.05), ('scenario hot spots', SC['Hot spots only'], -25.0, 0.05),
 ('strong sources with wet cover', (S[S.cls == 'strong source'].wet_land_1km > 0).sum(), 17, 0),
 ('towers with wet cover (%)', 100 * (S.wet_land_1km > 0).mean(), 63, 0.5),
 ('all 4 blocks sampled (%)', 100 * (O.n_blocks == 4).mean(), 98.6, 0.05),
]
res = pd.DataFrame(C, columns=['claim', 'computed', 'text', 'tol']); res['ok'] = (res.computed - res.text).abs() <= res.tol + 1e-9
res.to_csv(f'{OUT}/v3_number_check.csv', index=False)
pd.set_option('display.width', 200); print(res[~res.ok].to_string(index=False) if (~res.ok).any() else 'no failures')
print(f'{res.ok.sum()} of {len(res)} checks pass')
print('Checked in 06b_check_remaining_numbers.py: Fig. 1 statistics, class shares, tropical shares, caption counts. '
      'NOT RECHECKED here: diel morning dip (Fig. 2, qualitative); GF-EC monthly r = 0.85 at the validation towers (Supplementary Note 3, rerun_1124/val_pairs.py)')
