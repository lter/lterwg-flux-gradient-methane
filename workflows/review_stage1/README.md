# review_stage1 — NComms revision analyses (Nov 2026)

These scripts produced the revised manuscript ("Ecosystem-scale methane fluxes in terrestrial
uplands diverge from soil-sink expectations", NComms revision). They were copied on 2026-12-16
from `/Volumes/MaloneLab/Research/FluxGradient/METHANE_v3b_bouchet/review_stage1/`; the
originals and all their data/outputs (~470 MB) remain there. Only code, notes and the three
site-list CSVs were copied. `ecostress/Earthdata Token.txt` was deliberately NOT copied.

**Not yet runnable from the repo.** Most scripts were written in a Claude cloud workspace and
use hard-coded paths like `/home/claude/site/`, `/home/claude/ec/`, `/home/claude/memo/`,
`/home/claude/wc/` (WorldClim) and `/mnt/user-data/uploads/`. Inputs come from the v3b NEON
products made by the numbered R workflow (`SITE_DATA_FILTERED_Final_RSHP_ENSEMBLE_TotalFlux`,
ERA5 gap-fill outputs) plus AmeriFlux BASE / FLUXNET-CH4 files, SMUD, MeMo class values,
ESA WorldCover, MODIS LAI, WAD2M, WorldClim and SoilGrids. Paths need to be parameterised
before these are runnable for the Code Availability statement.

Language: mostly Python (pandas, scipy, scikit-learn, matplotlib, rasterio, pystac_client,
requests); a few R scripts.

## Folder → manuscript map (inferred from script names and outputs; please verify)

| Folder | What it does | Manuscript |
|---|---|---|
| `ameriflux_extract.py`, `fluxnetch4_extract.py`, `*_upland_sites*.csv` | Select upland EC towers from AmeriFlux BASE and FLUXNET-CH4 | Methods: 29 EC towers |
| `ec_uplands/` | EC ERA5-RF gap fill, daily/monthly EC series, LOSO, water-table extract | Methods; site classes |
| `ec_storage/` | EC storage (reported SCH4 or ρ·z·ΔC/Δt) → total flux | Methods (Eq. 9 for EC) |
| `new_data/` | Peeks at ICOS / other new tower data | exploratory |
| `daily/` | Observed-day and observed-month products, class assignment, combined GF+EC designs | Fig. 1, Results §1 |
| `site_drivers/` | Root-zone/deep saturation, soils, land cover, within-site day/month tests | Supp. Note 1, Supp. Table 1 |
| `tower_le/`, `lai_leafoff/`, `ecostress/` | LE/CO2 coupling, leaf-on/off, ECOSTRESS LST/ET heterogeneity | Results §1, §4; Supp. Note 1 |
| `class_distribution/`, `fig1_switching/` | Site classes, share of source days, AUCs | Fig. 1 |
| `diel_seasonal/` (+ `storage_check/`) | Diel and seasonal source share; morning storage dip | Fig. 2; Supp. Note 2 |
| `fig3_soilsink_benchmarks/` | SMUD chamber + MeMo vs tower fluxes; `make_fig3_long.py` builds the Fig. 3 input | Fig. 3 |
| `soilsink_matrix/` | Departure from MeMo; wet/vegetation/transport indices; correlations | Fig. 4; Supp. Fig. 9 |
| `soil_plus_enhancement/`, `memo_baseline/enhancement/` | MeMo + wet-area + vegetation-associated model (Eq. 10), LOSO, bootstrap | Results "A soil-sink model with two enhancements" |
| `memo_baseline/` (`memo.py`, `matrix/`, `global/`, `wad2m_nocrop/`) | MeMo class assignment; global points; WAD2M wetland removal, non-cropland domain | Table 1; Supp. Note 9, Supp. Table 7 |
| `global_upscale_terms/` | Global terms, maps, root-reach extrapolation | Fig. 5; Supp. Fig. 10 |
| `remaining_checks/` | AOA, data-coverage figure, uncertainty (v1), wind sectors | Supp. Notes 5, 10, 11; Supp. Figs 13, 15; Supp. Table 8 |
| `rerun_1124/` | Final reruns: `uncert_v3.py` (global uncertainty), `members.R` (GF ensemble members), `val_pairs.py` (validation), `month_loso.py`, `le_analysis_v71.py` | Supp. Notes 3, 4, 6; Supp. Fig. 11 |
| `review_gapfill/` | Nov 11 checks of gap-fill sufficiency and coverage for the reviewers (`gf_review.py`, `suff.py`, `cov.py`; read the NEON OUTPUT folder given as the first argument) | Supp. Note 2 |
| `rerun_1124/reviewer_analyses/` | No-prior gap fill comparison, coverage, workflow flowchart, FLUXNET-CH4 sensitivity, site weather, SoilGrids | Supp. Notes 2, 11; Supp. Figs 14–15 |
| `upscaling_path/`, `onestep/` | Earlier upscaling routes (soil-sink correction, one-step model) | superseded / exploratory |
| `figures_final/scripts/` | Final styled main and supplementary figures (`figstyle.py` shared) | Figs 1–5; Supp. Figs |

## Superseded scripts (moved 2026-12-16)

34 scripts were moved to `workflows/depreciaded/review_stage1/` (same sub-paths). Each was either
an exact duplicate, an earlier version of a script in the final chain, or an exploratory peek
whose output nothing reads:
- earlier enhancement fits without the MeMo baseline (`soil_plus_enhancement/model*.py`) and the
  matching pre-MeMo upscaling (`global_upscale_terms/{fit_boot,upscale,map}.py`)
- pre-styling figure scripts replaced by `figures_final/scripts/` (Fig. 1–5, top-20, root reach)
- turbulent-only versions replaced by `*_total` versions (matrix build, diel prep/fig)
- `uncert.py`, `uncert_v2.py` (replaced by `rerun_1124/uncert_v3.py`); `le_analysis.py`
  (replaced by `rerun_1124/le_analysis_v71.py`); `upscale_correction.py`; `new_data/*_peek.py`
- Nov-13 `ec_uplands/daily_ec.py` and `site_drivers/diel.py`, replaced by the Nov-20 versions.
  NOTE: the Nov-20 versions drop the `*(1800/res_s)` rescaling of `FCH4_mgC_30min` for EC towers
  with hourly records. Confirm this unit change is intended.

## Added from the Nov-20 workspace snapshot

`ec_storage/products/total_flux_products.tar.gz` (on the server) is a snapshot of the cloud workspace
after the switch to total flux. Scripts in it that were missing here were added:
`memo_baseline/refresh_flux.py` (swaps turbulent for total flux in `sites_memo.csv` and
`enh_memo/monthly.pkl`), `memo_baseline/departure_stats*.py`, `site_drivers/make_site_classes.py`,
`site_drivers/ec_deep_sm.py`, `ec_uplands/era5_ec.py`.

## Global budget chain (Table 1, Fig. 5) — verified 2026-12-16

1. `site_drivers/make_site_classes.py` → `site_classes.csv` (site flux and class from monthly means)
2. `memo_baseline/memo.py` + `memo_baseline/refresh_flux.py` → `sites_memo.csv`, `enh_memo/monthly.pkl` (total flux)
3. `memo_baseline/enhancement/fit_boot.py` → `full_params.npy`, `boot_params.npy`, `site_resid.csv`
   (`model3.py` = LOSO comparison of model designs)
4. `global_upscale_terms/prep_global.py`, `prep_local.py` (+ `upscaling_path/domain*.py` for
   `domain_sample_lc.csv`) → global point inputs
5. `memo_baseline/global/upscale.py` (exec'd by the next steps) → `memo_baseline/wad2m_nocrop/upscale_wad2m.py`
   → `points_wad2m.py` → `global_terms_wad2m_adj.csv`
6. `remaining_checks/aoa.py` → `continent_ecosystem_aoa.csv`; `rerun_1124/uncert_v3.py` → uncertainty
7. `figures_final/scripts/fig5_style.py` → Fig. 5

Checked against the server outputs:
- Table 1 global terms, all intervals, regional and land-cover splits =
  `global_upscale_terms/global_terms_wad2m_adj_total.csv`, byte-identical to the snapshot's
  `glob_memo/global_terms_wad2m_adj.csv`, row `Fw_mean|excess`.
- Inside/outside AOA columns (72.1/20.5 Mkm²; net +20.8/+30.7) = sums of `rem/continent_ecosystem_aoa.csv`.
- Uncertainty components and combined +13 to +93 (median +55) = `rerun_1124/uncert_v3.log`.

## Resolved 2026-12-16

- **Enhancement model (total flux).** `memo_baseline/enhancement/fit_boot.py` and `model3.py`, rerun
  unchanged on the snapshot's total-flux `enh_memo/monthly.pkl` (4,006 site-months, 42 GF + 29 EC sites).
  Logs: `memo_baseline/enhancement/*_totalflux.*`. The manuscript matches: a = 35.6 (boot 19.9–70.5),
  c₁ = 12.5 (1.35–18.2), c₂ = 0, Q10 = 1; weak-source enhancement +1.33 vs departure +2.88;
  LOSO (Soil + wetland + plant) ρ 0.42, MAE 5.22, weak MAE 1.85, AUC 0.65; ecosystem-type mean
  ρ −0.28, MAE 6.38. Exception: the random forest gave ρ 0.26, MAE 6.45 here vs 0.23 / 6.32 in the
  manuscript (sklearn 1.7.2 here, likely another version before; same conclusion).
- **Fig. 3 input.** `fig3_soilsink_benchmarks/make_fig3_long.py` rebuilds `fig3_long.csv` from the SMUD
  spreadsheet (÷0.75 unit fix), the five published chamber values, MeMo Table 9 and `sites_memo.csv`.
  It reproduces the Nov-20 file exactly (920/920 rows). The aridity rule needs a MAT > −10 °C guard,
  otherwise CA-RSB and RU-Cok (MAT ≈ −11.8 °C) get a negative de Martonne index and fall into "Arid".
  A copy sits next to `figures_final/scripts/fig3_total.R`.
- **No flux rescaling.** `FCH4_mgC_30min` is built as FCH4 × 1800 × 12.011e-6 in both extract scripts,
  i.e. already a per-30-min rate whatever the record interval, so `× 1800/res_s` was wrong. Only one
  EC tower records hourly (US-PFa). Its Fig. 1 daily mean × 48 / site flux = 1.05, so the figure data
  were not halved. The factor has been removed from the three active scripts that still had it
  (`daily/alldays.py`, `daily/ec_thinned.py`, `diel_seasonal/prep2.py`).
