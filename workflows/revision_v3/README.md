# revision_v3: where and when upland towers depart from the soil sink

## Reproduce everything (one command)

```
cd workflows/revision_v3
python run_all.py                                   # server mounted at /Volumes/MaloneLab/Research/FluxGradient
python run_all.py --data-root /path/to/METHANE_v3b_bouchet --out /path/to/new_folder
```

`run_all.py` reads `config.yaml`, checks the SHA-256 of all 19 pinned inputs, and runs every analysis script, every
figure script and both number checks in order, each in its own process, with a log per step in `<out>/logs/` and the
package versions in `<out>/logs/environment.txt`. A full run takes about two minutes. `--only 13 06` or `--from 17`
reruns part of the chain. `python run_all.py --pin` rewrites the checksums after an input is deliberately replaced.

- Python 3.10+ with numpy, pandas, scipy, statsmodels, scikit-learn, matplotlib, pyyaml (versions of the verified run:
  `METHANE_v3b_bouchet/revision_v3_repro/outputs_clean_20261217/logs/environment.txt`).
- Fig. 3 is drawn in R (`figures/fig3.R`: ggplot2, dplyr, patchwork, scales). If `Rscript` is not on the PATH the
  runner skips it and prints the command to run it by hand.
- Inputs: snapshot files that the Dec-2026 analyses used are pinned in `METHANE_v3b_bouchet/revision_v3_repro/inputs/`;
  the rest are read in place on the server (`config.yaml` lists each with a note).
- Verified 2026-12-17: a clean run reproduces the Dec-16 outputs (40 of 49 tables identical, 8 within 1e-6 from the
  optimizer in the global refit), and all 207 + 28 manuscript numbers pass (`06_check_numbers.py`,
  `06b_check_remaining_numbers.py`).

### What is not rerun by `run_all.py`
- The NEON gradient-flux processing (R workflow `workflows/00_*`–`09_*`, run on Bouchet) and the AmeriFlux/FLUXNET-CH4
  extraction and gap filling in `review_stage1/`: their products are the pinned inputs.
- `19_global_monthly_lai.py` (downloads MODIS LAI; needs network): its output is pinned as `LAI_MONTHLY`.
- Numbers in Methods that come from those upstream products and are not recomputed here: the GF and EC data-coverage
  counts (1,345 and 1,097 site-months), the gap-fill shares (8.9%, 85.0%, ...), the gap-fill sensitivity (same sign at
  42 sites, same class at 41), storage sign changes at four GF sites and EC storage <= 0.25 mg C m-2 d-1, WAD2M
  inundation at tower cells, soils (60 mineral, 11 organic-rich), and the validation-tower agreement (r = 0.85). See
  `repro/repro_report.md`.


Analyses behind the "Manuscript v3" tab (Dec 2026). They make the measured departures from the MeMo
soil sink the result, explained by wetness and vegetation, and keep the global upscaling only as a
thought experiment. Run in order; each script reads the previous ones' outputs from `OUT`.

| Script | Does | Main outputs |
|---|---|---|
| `01_departure_tables.py` | Site departures (gap-filled site-mean total flux minus MeMo class value) with wetness and vegetation attributes; observed-only site-months (>= 30 measured half-hours on >= 3 days, day-block balanced) | `site_departures.csv`, `sitemonth_observed.csv` |
| `02_where.py` | Spearman of site departure with 13 wetness/vegetation variables and 2 indices, Holm-corrected; wetness x vegetation terciles; two-index model | `where_spearman.csv`, `where_terciles.csv`, `where_model.csv`, `site_departures_indexed.csv` |
| `03_when.py` | Share of observed months above MeMo (by site, class, month); leaf-on/off and frozen/thawed paired tests; mixed model with between-site and within-site terms | `when_*.csv` |
| `04_gf_offset.py` | Shifts all GF fluxes by -3 to +2 mg C m-2 d-1 and recomputes the main results | `gf_offset_sensitivity.csv` |
| `05_thought_experiment.py` | Global scenarios from the existing upland points, no refit; uniform departure that cancels the soil sink | `thought_experiment_*.csv` |
| `06_check_numbers.py` | Checks 99 numbers quoted in the v3 text against the outputs above | `v3_number_check.csv` |

Figures (Fig. 4 where, Fig. 5 when, Supplementary offset figure) were drawn in Claude Science cells from
these outputs; their code will move into a script in the reproducibility step.

## Inputs (environment variables, to become a config file)

- `MONTHLY_PKL`: total-flux site-month table, `enh_memo/monthly.pkl` from the Nov-20 snapshot
  (`METHANE_v3b_bouchet/review_stage1/ec_storage/products/total_flux_products.tar.gz`). It was written by
  pandas 3; with pandas 2 it has to be re-saved first (string columns rebuilt as object columns).
- `SITES_MEMO`: `memo/sites_memo.csv` (snapshot). `MATRIX_SITE`: `review_stage1/soilsink_matrix/matrix_site_data_total.csv`.
- `GF_30MIN`: `review_stage1/diel_seasonal/storage_check/gf_components.csv.gz` (observed GF half-hours, total flux).
- `EC_DIR`: snapshot `ec/` folder (`<SITE>.csv.gz`, observed total flux).
- `GLOBAL_POINTS`: snapshot `glob_memo/global_points_terms_wad2m_adj.csv`; `GLOBAL_AOA`: snapshot `rem/global_points_aoa.csv`.
- `FIG3_LONG`: `review_stage1/fig3_soilsink_benchmarks/fig3_long.csv` (for the chamber checks in 06).
- `OUT`: output folder (default `revision_v3`).

Outputs and figures from the Dec-16 run are on the lab server in `METHANE_v3b_bouchet/revision_v3/`.

## Mechanism and root-zone scripts (added 2026-12-16)
- `07_mechanism.py`: planned test of wetness (wetland + open water within 1 km), vegetation (mean percentile of peak LAI, GPP, ET) and their interaction, Holm over three terms; exploratory root-zone water. Writes `mechanism_planned.csv`, `mechanism_rootzone_exploratory.csv`.
- `08_rootzone_productivity.py`: exploratory test of whether LAI, MODIS GPP and MODIS NPP matter when water reaches the root zone (map-based root reach; ERA5-Land root zone above field capacity; monthly), and the NPP check that decides whether global GPP is fetched (rule fixed in the header). Needs `MODIS_SITE` (= `review_stage1/upscaling_path/site_modis_annual.csv`). Writes `rootzone_productivity_site.csv`, `rootzone_productivity_month.csv`, `npp_check.csv`.
- Naming: in `enh_memo/monthly.pkl` and `matrix_site_data_total.csv` the columns `soil_sink_SMUD` and `delta_SMUD` are historical names that hold MeMo values. Scripts now use `soil_sink_MeMo2` and rename `delta_SMUD` to `departure_MeMo` on load. No SMUD value enters any soil-sink estimate; SMUD appears only as context records in Fig. 3.

## Precipitation fix and further tests (added 2026-12-16)
- `00_map_fix.py`: tower MAP was doubled (half-hourly tables repeat hourly ERA5-Land precipitation); halves it at all towers but US-PFa, recomputes MeMo classes (GUAN, JERC, LENO, OSBS move to tropical deciduous) and writes `sites_memo_mapfix.csv` and `monthly_mapfix.pkl`. Run it first and point `SITES_MEMO` and `MONTHLY_PKL` at these files for every later script.
- `13_within_site_and_matching.py`: between-year test, rain-pulse test, scaling with wet-cover fraction, leave-one-out influence and bootstrap class medians.
- `14_fig3_long_mapfix.py`: rebuilds the tower rows of `fig3_long.csv` with corrected MAP (MOAB, SRER join the arid group); the repo copies of `fig3_long.csv` are now this version.
- `15_global_classes_figure.py`: final Results figure `global_departure_classes.png`.
- `16_matched_sites.py`: wet-cover sites against matched dry sites.
- The thought-experiment terms were refitted with the corrected baseline (parameters changed by < 2%) and the global W and V terms rescaled (`global_points_terms_mapfix.csv`, `global_points_aoa_mapfix.csv`); point `GLOBAL_POINTS` and `GLOBAL_AOA` at these for `05_thought_experiment.py`.
- Outputs from before the fix are kept in the server's `revision_v3/pre_mapfix/`.
- `17_global_table_and_class_estimate.py`: Table 1 refitted with the corrected baseline (central values and coefficient-bootstrap intervals, `table1_global_terms_mapfix.csv`), MeMo class-value uncertainty, the class-median global estimate (`class_based_global.csv`) and vegetation at sites without wet cover (`dry_site_vegetation.csv`). The interannual, GF-ensemble and joint uncertainty components need `member_means.csv` and the global monthly LAI table, which are not in this snapshot, so they are not recomputed.
- `18_dry_site_screen.py`: 25 site variables against departure at the 26 sites without wet cover (`dry_site_screen.csv`) and the within-site wetness/temperature/greenness contrast between dry and wet-cover sites (`dry_vs_wet_within_site.csv`).

## Scripts added after 2026-12-16
- `09_dynamic_wetness.py`: monthly wetness index (tower soil moisture, ERA5-Land fill rescaled to the tower, porosity, wet cover counted as saturated) and its site- and month-level tests.
- `10_greenness_timing.py`: leave-one-site-out test of whether the within-site effects predict the timing of departures.
- `11_variance_decomposition.py`: between- and within-site variance shares with and without drivers.
- `12_weighted_hierarchical.py`: precision-weighted (random-effects meta-regression) and site-month mixed-model versions of the planned test.
- `17a_global_points_mapfix.py`: rescales the global wet-area and vegetation terms to the precipitation-corrected fit (was a notebook cell on 2026-12-16).
- `19_global_monthly_lai.py`: monthly MODIS LAI at the 4,537 global points (Planetary Computer; not rerun by `run_all.py`).
- `20_global_uncertainty.py`: exact global uncertainty components, Table 1 (v4) and leave-tower-out refits.
- `05_thought_experiment.py` now also writes `thought_experiment_uniform.csv` and `thought_experiment_tropics.csv`.
- `06b_check_remaining_numbers.py`: numbers in the merged Manuscript tab not covered by 06.
- `figures/`: `fig_data.py` (day, hour and month tables for Figs 1-2, rebuilt from the pinned half-hours), `fig1.py`, `fig2.py`, `fig3.R`, `fig4.py`, `fig5.py`, `sfig16.py`; shared style in `figstyle.py`, `_common.py`. Figures go to `<out>/figures/`.
