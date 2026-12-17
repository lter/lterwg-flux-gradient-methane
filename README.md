# lterwg-flux-gradient-methane

Principal Investigators:
- Sparkle Malone (Yale School of the Environment)

## Overview

This repository contains the analysis workflow for NEON CH4 flux-gradient data, including site-level flux processing, ERA5-driven gap-filling, and spatial upscaling to a global upland terrestrial CH4 budget using a two-stage Random Forest model (source-probability classification + magnitude regression).

The master script is `workflows/WorkFlow.R`. It sources numbered workflow scripts in order (01 → 17, then 19 — step 18 is reserved and not currently in use). Run the full pipeline end-to-end by sourcing `WorkFlow.R`, or run individual steps as needed.

## Workflow Scripts

Scripts are named `##_STEP_Description.R` where `##` is the run order and `STEP` is the major phase (`NEON`, `Global`, or `Supp`).

**NEON Data Processing**

Steps 01–03 (Nov 2026) run on the v3b gradient fluxes (`NEON_GradientFlux_EDI_2021_2026_v3b`):

- `03_NEON_EnsembleNoEC.R` — Step 01. Filters and despikes the CH4 gradient fluxes (dConc SNR ≥ 3, tracer SNR ≥ 3 for MBR, u* threshold; median ± 6 MAD by day/night × season) and writes the filtered CH4 files plus the no-EC (Supplement S2) diagnostics `NEON_CH4_noEC_*.csv`. Files it replaces are archived to `METHANE/archive_2026-11_pre_v3b/`. `noec.checkpoint.only <- TRUE` with a `checkpoint.dir` runs one site per cluster job; a final all-site run restores the checkpoints and writes the combined files.
- `02_NEON_SensorHeightPairs.R` — Identifies reliable sensor height pairs (RSHP; CCC ≥ 0.5 against EC) for CO2 and H2O from the v3b evaluation (`SITES_One2One_AA_AW_2021_2026_v3b.RData`). CH4 has no EC at NEON, so the CH4 pairs are the CO2 RSHPs (`RSHP.CH4`); sites with no CO2 RSHP are listed in `CH4.fallback.sites`.
- `03_NEON_EnsembleGapfill.R` — Builds the 30-min CH4 ensemble: equal-weight mean of the CO2-RSHP pairs; at `CH4.fallback.sites`, the no-EC rule of essd-2026-413 Supplement S2 (AA MBR reference plus AE/WP pairs with CCC ≥ 0.5 against it, rescaled). Writes `CH4_PAIR_SELECTION.csv` (pairs and rule used at each site).
- `01_NEON_FilterQC.R` — Original filter step (superseded; kept for reference).
- `04_NEON_TotalFlux.R` — Adds the v3b storage flux (`<SITE>/<SITE>_STORAGE_FLUX_30min.csv`, CH4, `storage_flux_filled`) to the ensemble gradient flux to give total CH4 flux.
- `00_NEON_UpdateSoilMoisture.R` — Runs after 04 and before 05 to refresh missing monthly soil covariates from NEON DP1.00094.001. Uses the existing 30-minute, vertical-position-501 aggregation across soil plots, records source URLs/releases/checksums, and archives the original monthly R data. Downloads require `NEON_TOKEN` in a local `.Renviron` file (already git-ignored). Optional `SOIL_START_MONTH` and `SOIL_END_MONTH` environment variables prefetch an explicit month range for all metadata sites; otherwise missing months are inferred from the total-flux record.

**Site-level Analysis**

- `05_NEON_FluxAnalysis.R` — Computes standardized 30-min flux means, sampling-adjusted daily totals, and annual budgets; classifies sites as sources or sinks. Missing monthly soil moisture does not exclude valid flux observations; the soil refresh writes a separate site-month coverage report.
- `06_NEON_ERA5Gapfill.R` — ERA5-driven half-hourly gap-filling using Random Forest models fit to ERA5-Land covariates.
- `07_NEON_SiteMap.R` — Generates the site map figure used in the methods section.
- `08_NEON_Figures.R` — Produces all publication figures from NEON flux products (run after steps 05–06).
- `09_NEON_FLUXNETComparison.R` — Compares ERA5-gapfilled NEON annual budgets to published FLUXNET, process-model, and chamber reference rates (Delwiche et al. 2021). Also classifies NEON sites as climatically "Arid" (aridity_index = MAP / (MAT+10) below a fixed threshold, matching the definition used in steps 12/13) — no NEON site carries a literal "Arid" EcoType label, so this is how the two arid-analog sites (JORN, SRER) are identified for the ecosystem-comparison figures.

**Global Budget / Spatial Upscaling**

- `10_Global_DownloadERA5Land.R` — Downloads ERA5-Land monthly gridded climate inputs from Copernicus CDS.
- `11_Global_DownloadMODIS_WAD2M.R` — Downloads and processes MODIS MCD12C1 land cover (classified into 5 EcoType codes; water, permanent wetlands, urban/built-up, and snow/ice are excluded) and WAD2M inundation data (used to down-weight, not exclude, cell area) for spatial upscaling. The processed MODIS files are a hard requirement for step 13 — the Ecoregions-biome fallback it would otherwise use cannot distinguish cropland/urban/wetland from upland cover.
- `12_SourceProp_MagnitudeModels.R` — Fits the two-stage Random Forest model: Stage 1 is a balanced binary source-probability classifier (P(source)); Stage 2 is a log-magnitude regression, fit separately for weak-sink and weak-source conditions. Climatically "Arid" site-months (JORN, SRER) are excluded from Stage 1 and from Stage 2's source-magnitude model, and are instead routed to a forced-sink prediction — see the script's header docstring for the empirical rationale. Stage 2 performance is now reported with Lin's concordance correlation coefficient (CCC) decomposed into precision (r) and accuracy (C_b), plus mean bias, alongside RMSE/MAE. Static site attributes (EcoType, MAP, MAT) are drawn from `OUTPUT/NEON_scale_annual_budget_summary.csv` (regenerated by step 05) rather than the orphaned `OUTPUT/30min_site_behavior.csv`. Saves a model bundle consumed (not refit) by step 13. Its bundled `binary_threshold` currently remains 0.5; 0.85 is being evaluated as a separate monthly classification/budget sensitivity, not yet adopted in production.
- `12b_Model_FIGURES_RF.R` — Model-performance figures (calibration, Stage 1 classification skill, variable importance, observed-vs-OOB-fitted magnitude) from step 12's output.
- `12c_GeneralizationTest.R` — Leave-one-site-out (LOSO) cross-validation of the Stage 2 magnitude models: refits Stage 1/2 on all NEON sites but one, scores the held-out site, and repeats for every site. Diagnostic only — does not touch the production model bundle that step 13 uses. Slower than the other steps.
- `13_Global_SpatialUpscalingRF.R` — Applies the model bundle fit in step 12 to the global upland grid (does not fit or refit anything itself); produces monthly predictions under three flux-expression approaches (Continuous, Dichotomous, All-Sink). The continuous probability-weighted approach has no hard cutoff; the Dichotomous approach reads `binary_threshold` from the model bundle (currently 0.5). Requires processed MODIS land-cover files from step 11 and will stop with an explicit error if they're missing.
- `14_Global_SpatialUpscalingFiguresRF.R` — Standalone figure script for the RF upscaling pipeline; loads pre-computed outputs from step 13 (and, for one figure, step 12) and regenerates all publication figures without re-running the projection. Observed-vs-fitted magnitude panels are annotated with CCC (and its accuracy factor C_b) and mean bias.

**Supplemental**

- `15_Supp_FluxJustification.R` — Addresses reviewer concerns about canopy storage bias, wetland footprint contamination, and within-canopy mixing artifacts.
- `16_Supp_GapfillUncertainty.R` — Sensitivity analysis testing whether source/sink classification is robust to systematic flux-magnitude scaling (0.5×–2.0×).
- `17_Supp_BudgetUncertainty.R` — Quantifies how systematic FG flux bias (±50%, multiplicative) propagates into the spatially upscaled continental CH4 budget (Tg CH4 yr⁻¹) across the three upscaling approaches.
- `19_Supp_NEONRepresentativeness.R` — Dissimilarity-index (DI) / Area-of-Applicability (AOA) analysis comparing NEON's training-data climate space to the global upland upscaling grid, to characterize how representative the NEON network is of the domain it's used to predict over.

**Source-probability threshold audit (diagnostic; not part of `WorkFlow.R`)**

- `workflows/check/SourceProbability_NestedThreshold_LOSO.R` — Nested leave-one-site-out validation of monthly source/sink thresholds. It selects cutoffs within inner site-held-out folds using equal-site balanced accuracy, then evaluates them on an untouched outer site. Current gapfill results support a forest cutoff near 0.85 (median 0.85, IQR 0.82–0.87); eight grassland test sites had no held-out sink months, and shrubland has only three sites, so their cutoffs are not identified.
- `workflows/check/SourceProbability_MonthlyThreshold_BudgetSensitivity.R` — Applies uniform monthly cutoffs to the saved global cell-month predictions and compares annual budgets. On the current inputs, the uniform 0.85 sensitivity gives +21.56 Tg CH₄/yr averaged over 2000–2025, versus +125.32 at 0.5. Applying 0.85 to every ecosystem is an explicit transfer assumption: NEON only directly supports it for forest. The probability-weighted continuous estimate remains primary, and the production bundle cutoff remains 0.5.
- Results are written under `Upscaling_Monthly_RF/OUTPUT/` in `source_probability_monthly_threshold_loso_report.md`, `source_probability_nested_threshold_loso_*.csv`, and `source_probability_monthly_threshold_annual_budgets_*.csv`. These results use the current NEON gapfilled-flux inputs. Since those gapfilled fluxes are being recalculated, rerun both diagnostics after the refreshed flux outputs and regenerated `NEON_scale_annual_budget_summary.csv` are final; treat the reported cutoff and budget as provisional until then.
- `20_Supp_NEON_SiteMetadata_MODIS_Inundation_Table.R` — Builds a per-site attribute table for the NEON CH4 flux-gradient sites, combining NEON/AmeriFlux metadata (IGBP class and site description), MODIS MCD12C1 land cover (both the raw IGBP majority class and the project's derived 5-class ecotype), and the range (min/max/mean) of WAD2M monthly inundated fraction (Fw, 2000–2020) at each site's 0.5° cell. Also flags whether each site is included in the upland source/sink models (steps 12/13). Writes `OUTPUT/NEON_site_metadata_landcover_inundation.csv`. Standalone supplemental table (like 12b/12c) — not sourced by the master `WorkFlow.R`; requires the MODIS files from step 11.

**Alternative / Non-RF Upscaling (not run in main workflow)**

- `13alt_Global_SpatialUpscalingMonthly.R` — Older class-balanced source-probability upscaling using ERA5-Land grids (no Random Forest); retained for comparison.
- `14alt_Global_SpatialUpscalingFigures.R` — Figures for the non-RF upscaling approach above.

Deprecated scripts have been moved to `workflows/depreciaded/` and are not part of the active workflow.

## Revision analyses (Nature Communications, Nov–Dec 2026)

The revised manuscript ("Ecosystem-scale methane fluxes in terrestrial uplands diverge from soil-sink
expectations") no longer uses the random-forest upscaling of steps 12–14. Its results come from the
analyses in `workflows/review_stage1/` (mostly Python), which take the v3b NEON products from steps
01–06 and add 29 upland eddy-covariance towers, the MeMo soil-sink baseline, the soil-sink-plus-enhancement
model (Eq. 10) and the global upland terms (Table 1). `workflows/review_stage1/README.md` maps each folder to
the figures, tables and Supplementary Notes it produces, gives the run order for the global budget, and
records which manuscript numbers were checked against the outputs.

- Scripts were written in a cloud workspace and still use `/home/claude/...` paths; inputs and outputs are on
  the lab server at `/Volumes/MaloneLab/Research/FluxGradient/METHANE_v3b_bouchet/review_stage1/` (a snapshot of
  the total-flux workspace is `ec_storage/products/total_flux_products.tar.gz` there).
- `figures_final/scripts/` makes the final Figs 1–5 and supplementary figures;
  `fig3_soilsink_benchmarks/make_fig3_long.py` builds the Fig. 3 input from SMUD, MeMo and the tower means.
- `memo_baseline/enhancement/*_totalflux.*` are the logs of the total-flux model fit and leave-one-site-out test.
- Steps 12–14, 16, 17 and 19 below are kept for the first submission and the response to reviewers.

Diagnostics added for the revision: `workflows/check/SNR_SE_test/` (SD vs SE signal-to-noise filters for CH4 and
the no-EC pair rule) and `workflows/check/flow.compare.CH4.old_new.R` (May vs Oct 2026 CH4 gradient fluxes).

Superseded copies are in `workflows/depreciaded/`: `review_stage1/` (34 earlier versions of revision
scripts), `scripts_20261111/` (Nov 11 copies of steps 06, 08 and 17) and `ch4_pair_rule_patch_20261028/`
(Oct 28 patch of steps 02 and 03, now part of those scripts).

Scripts for the v3b EDI dataset and the CO2/H2O evaluation (on the server under `EDI_v3b_scripts/` and the
top-level `*_v3b` run scripts) belong to `lterwg-flux-gradient` and `lterwg-flux-gradient-eval`, not this repo.

## Validation Workflow

The validation pipeline is independent of the main workflow and lives in `workflows/Validation/`. It tests the flux-gradient method against co-located eddy-covariance measurements at three tower sites: SE-Sto (subarctic peat mire, Sweden), SE-Svb (boreal forest with a tall atmospheric profile tower, Sweden), and US-Uaf (boreal black spruce forest over permafrost, Alaska).

Run the validation end-to-end by sourcing `workflows/Validation/Workflow_Validation.R`, which runs steps in order 01 → 02 → 02a → 02b → 05 → 06 → 07. Steps 03/04 (a former diel CH4 analysis and its figures) have been removed from the pipeline; FG-vs-EC agreement is fully covered by steps 05 and 07 without that added modeling cost.

**Validation Scripts**

- `01_VAL_FilterQC.R` — Applies quality filters to raw validation site gradient flux data and computes QC flags.
- `02_VAL_SensorHeightPairs.R` — Identifies representative sensor height pairs (RSHP) for each validation site using a tiered concordance correlation coefficient (CCC) filter on CH4 directly (Tier 1: CCC > 0.1; Tier 2: 0 < CCC ≤ 0.1; Tier 3: best available CCC even if ≤ 0, flagged for caution), applied within candidate pairs allowed by each site's canopy structure.
- `02a` (**not a numbered file in this repo**) — Estimates single-point-approximation storage flux for all three sites. Sourced from the sibling repository `lterwg-flux-gradient` (`workflows/Validation/flow.validation.storage.R` and `VAL_StorageFlux_SinglePoint.R`), not from this repo — a dependency worth knowing about before running the validation pipeline standalone.
- `02b_VAL_TotalFlux.R` — Combines ensemble gradient flux with the single-point storage estimate from 02a to produce total flux (FG_total), falling back to gradient-only flux where no storage estimate is available for a given half-hour.
- `05_VAL_FluxAnalysis.R` — 30-min, daily, and annual flux analysis for both FG and EC fluxes through parallel pipelines for direct comparison.
- `06_VAL_ERA5Gapfill.R` — ERA5-driven half-hourly gap-filling for FG and EC fluxes at validation sites; adapted from `06_NEON_ERA5Gapfill.R`.
- `07_VAL_Supplement.R` — Supplemental figures justifying the FG validation approach (CCC metrics, bias assessment, storage/canopy-height relationship).
- `VAL_CounterGradientFilter.R` — Exploratory counter-gradient QC filter; not part of the main pipeline, retained for reference.

## Folder Structure

```
workflows/
  WorkFlow.R           # Master script — sources steps 01-17, then 19 (18 reserved)
  01-17_*.R, 19_*.R     # Numbered workflow scripts (NEON, Global, Supp)
  12b_*, 12c_*.R        # Model-performance figures / LOSO generalization test (run alongside 12)
  20_Supp_*.R           # Standalone supplemental site-metadata table (not in main workflow)
  13alt_*, 14alt_*.R    # Alternative non-RF upscaling scripts (not in main workflow)
  Validation/           # Independent validation pipeline (steps 01-02b, 05-07)
  check/                # QC audit scripts and diagnostic figures
  review_stage1/        # Revision analyses (Python) behind the revised manuscript; see its README
  depreciaded/          # Archived scripts no longer used in any workflow
functions/              # Shared R functions sourced by workflow scripts
exploratory/            # Exploratory analyses (not part of main workflow)
FIGURES/                # Output figures
```

Note: figure scripts have been cleaned up so panel titles/captions live in the manuscript rather than baked into the images (panels now carry only letter tags), and main-text figure outputs are named by their manuscript number (e.g., `FIGURE3_*`, `FIGURE4_*`).

## Naming Convention

Workflow scripts follow the pattern `##_STEP_Description.R`:
- `##` — two-digit run order (letter-suffixed steps like `12b`/`12c` run alongside their base-numbered step)
- `STEP` — major phase: `NEON`, `Global`, `Supp`, or `VAL` (validation)
- `Description` — brief CamelCase description of what the script does

## Contributing Guidelines & Style Guide

When you have a group of people collaborating on a shared project (particularly a code-heavy one), it can be nice to create some guidelines to make sure everyone is contributing in consistent ways. Similarly if your group reaches consensus on a 'style' of file names and/or code it can be good to formalize those rules as well. The standard convention in GitHub is to create a file called "CONTRIBUTING.md" that contains all of this information. If you want some inspiration check out the LTER Scientific Computing team's [CONTRIBUTING.md](https://github.com/lter/scicomp/blob/main/CONTRIBUTING.md) document!

## Related Repositories

- `lterwg-flux-gradient` — sibling repository containing shared flux-gradient functions and the validation storage-flux estimation scripts sourced by `Workflow_Validation.R` step 02a.
- `lterwg-flux-gradient-eval` — sibling repository containing shared evaluation/CCC functions (`functions/calc.One2One.CCC_testing.R`) sourced by the validation sensor-height-pair and counter-gradient-filter scripts.

## Supplementary Resources

LTER Scientific Computing Team [website](https://lter.github.io/scicomp/) & NCEAS' [Resources for Working Groups](https://www.nceas.ucsb.edu/working-group-resources)
