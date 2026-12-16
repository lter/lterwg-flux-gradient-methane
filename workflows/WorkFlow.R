# WorkFlow.R
# Master workflow for NEON CH4 flux-gradient analysis and global budget.
# Run scripts in order (01 -> 17, then 19). Each step sources a numbered
# workflow script. (18 is reserved/not yet in use.)

library(tidyverse)
library(ggplot2)
library(ggpubr)
library(sf)

# -------------- Change this stuff -------------
DirRepo.ch4 <- "/Users/sm3466/Library/CloudStorage/Dropbox-YSE/Sparkle Malone/Research/FluxGradient/lterwg-flux-gradient-methane"
DirRepo.eval <- "/Users/sm3466/Dropbox-YSE/Sparkle Malone/Research/FluxGradient/lterwg-flux-gradient-eval"

setwd(DirRepo.ch4)
localdir     <- Sys.getenv("LOCALDIR_FLUXGRADIENT", "/Volumes/MaloneLab/Research/FluxGradient")
localdir.ch4 <- Sys.getenv("LOCALDIR_CH4", file.path(localdir, "METHANE"))
# One validation directory for all downstream consumers (12d and 17).
Sys.setenv(LOCALDIR_VAL = Sys.getenv("LOCALDIR_VAL", file.path(localdir, "Validation_Sites")))
DnldFromGoogleDrive <- FALSE # TRUE = grab files from Google Drive; FALSE = use local copies

email <- 'sparklelmalone@gmail.com'
googledrive::drive_auth(email = TRUE)
drive_url    <- googledrive::as_id("https://drive.google.com/drive/folders/1Q99CT77DnqMl2mrUtuikcY47BFpckKw3")
data_folder  <- googledrive::drive_ls(path = drive_url)

metadata  <- read.csv('/Volumes/MaloneLab/Research/FluxGradient/Ameriflux_NEON field-sites.csv')
site.list <- metadata$Site_Id.NEON %>% unique

# ── NEON DATA PROCESSING ──────────────────────────────────────────────────────

# 01-03 (Nov 2026) CH4 on the v3b fluxes (NEON_GradientFlux_EDI_2021_2026_v3b) with the 28 Oct 2026 pair rule.
# 01  Filter + despike CH4 (03_NEON_EnsembleNoEC.R; SD-based SNR >= 3, tracer SNR >= 3 for MBR, u* threshold,
#     median +/- 6 MAD despike by day/night x season). Writes NEON_GradientFlux_Data_Filter/*_CH4.Rdata and the
#     no-EC (S2) diagnostics NEON_CH4_noEC_*.csv; files it replaces are copied to METHANE/archive_2026-11_pre_v3b/.
#     Its own S2 ensemble is replaced by step 03 below.
# 02  CH4 pairs = CO2 RSHPs (CCC >= 0.5 vs CO2 EC, v3b evaluation: SITES_One2One_AA_AW_2021_2026_v3b.RData);
#     sites with no CO2 RSHP -> CH4.fallback.sites.
# 03  CH4 ensemble: mean of the CO2-RSHP pairs; at fallback sites the S2 rule (AA MBR reference + AE/WP with
#     CCC >= 0.5 against it, rescaled). Writes SITE_DATA_FILTERED_Final_RSHP_ENSEMBLE.Rdata and CH4_PAIR_SELECTION.csv.
# On Bouchet these steps run through bouchet/run_ch4_v3b.sh (per-site array for step 01, then 01-combine, 02-04).
gf.dir       <- fs::path(localdir, "NEON_GradientFlux_EDI_2021_2026_v3b")
one2one.file <- fs::path(localdir, "NEON_GradientFlux_Data_Filter/SITES_One2One_AA_AW_2021_2026_v3b.RData")
upload.drive <- FALSE
sites.run    <- NULL   # c("KONZ","TALL") writes *_TEST files only (step 01)

message('Step 01: CH4 filter + despike (v3b)...')
source(fs::path(DirRepo.ch4, 'workflows/03_NEON_EnsembleNoEC.R'))

message('Step 02: CH4 pairs from CO2 RSHPs...')
source(fs::path(DirRepo.ch4, 'workflows/02_NEON_SensorHeightPairs.R'))

message('Step 03: CH4 ensemble...')
source(fs::path(DirRepo.ch4, 'workflows/03_NEON_EnsembleGapfill.R'))

# Original steps 01-03 (kept for reference; superseded Oct 2026). The old step 03 averaged FG_mean over
# CO2, H2O and CH4 together because SITE_DATA_FILTERED was not subset to CH4. (Steps 02/03 above are the
# CH4-only rewrites of these files.)
if (FALSE) {
  # 01 Filter raw NEON gradient flux data and compute QC flags
  message('Step 01: Filtering NEON data...')
  source(fs::path(DirRepo.ch4, 'workflows/01_NEON_FilterQC.R'))

  fileSave <- fs::path(localdir.ch4, "/NEON_GradientFlux_Data_Filter/SITE_DATA_FILTERED_CH4.Rdata")
  save(SITE_DATA_FILTERED, file = fileSave)
  googledrive::drive_upload(media = fileSave, overwrite = T, path = drive_url)

  fileSave <- fs::path(localdir.ch4, "/NEON_GradientFlux_Data_Filter/SITES_MBR_9min_FILTER_CH4.Rdata")
  save(SITES_MBR_9min_FILTER, file = fileSave)
  googledrive::drive_upload(media = fileSave, overwrite = T, path = drive_url)

  fileSave <- fs::path(localdir.ch4, "/NEON_GradientFlux_Data_Filter/SITES_AE_9min_FILTER_CH4.Rdata")
  save(SITES_AE_9min_FILTER, file = fileSave)
  googledrive::drive_upload(media = fileSave, overwrite = T, path = drive_url)

  fileSave <- fs::path(localdir.ch4, "/NEON_GradientFlux_Data_Filter/SITES_WP_9min_FILTER_CH4.Rdata")
  save(SITES_WP_9min_FILTER, file = fileSave)
  googledrive::drive_upload(media = fileSave, overwrite = T, path = drive_url)

}

# 04 Combine ensemble gradient flux with v3b storage flux (<SITE>_STORAGE_FLUX_30min.csv) to get total flux
message('Step 04: Computing total flux...')
source(fs::path(DirRepo.ch4, 'workflows/04_NEON_TotalFlux.R'))

# ── SITE-LEVEL ANALYSIS ───────────────────────────────────────────────────────

# 05 30-min flux analysis: standardized means, daily totals, annual budgets
# Refresh monthly soil covariates to cover the current flux record (requires NEON_TOKEN).
message('Updating missing NEON soil-moisture covariates...')
source(fs::path(DirRepo.ch4, 'workflows/00_NEON_UpdateSoilMoisture.R'))
message('Step 05: 30-min flux analysis...')
source(fs::path(DirRepo.ch4, 'workflows/05_NEON_FluxAnalysis.R'))

# 06 ERA5-driven half-hourly gap-filling for NEON sites
message('Step 06: ERA5 half-hourly gap-fill...')
source(fs::path(DirRepo.ch4, 'workflows/06_NEON_ERA5Gapfill.R'))

# 06c Site-specific subsampling uncertainty -> monthly and site exchange classes
message('Step 06c: subsampling uncertainty and exchange classes...')
source(fs::path(DirRepo.ch4, 'workflows/06c_NEON_SubsampleUncertainty.R'))
# 05 again so its tables use the 06c site classes
source(fs::path(DirRepo.ch4, 'workflows/05_NEON_FluxAnalysis.R'))

# 06b Site data-coverage flags (limited data / low coverage), used to mark sites in Figure 1 etc.
message('Step 06b: data-coverage flags...')
source(fs::path(DirRepo.ch4, 'workflows/06b_NEON_DataCoverageFlags.R'))

# 07 Site map figure (methods)
message('Step 07: Site map...')
source(fs::path(DirRepo.ch4, 'workflows/07_NEON_SiteMap.R'))

# 08 Publication figures from NEON flux products
message('Step 08: NEON figures...')
source(fs::path(DirRepo.ch4, 'workflows/08_NEON_Figures.R'))
# FIGURE 1- 2 and supplemental figures S2.1 and 

# 09 Compare ERA5-gapfilled NEON fluxes with FLUXNET reference rates
message('Step 09: FLUXNET comparison...')
source(fs::path(DirRepo.ch4, 'workflows/09_NEON_FLUXNETComparison.R'))
## OUTPUT/CH4_flux_medians_by_source_and_behavior.csv

# ── GLOBAL BUDGET / SPATIAL UPSCALING ────────────────────────────────────────

# 10 Download ERA5-Land monthly gridded climate inputs
message('Step 10: Download ERA5-Land...')
source(fs::path(DirRepo.ch4, 'workflows/10_Global_DownloadERA5Land.R'))

# 11 Download and process MODIS land cover and WAD2M inundation inputs
message('Step 11: Download MODIS/WAD2M...')
source(fs::path(DirRepo.ch4, 'workflows/11_Global_DownloadMODIS_WAD2M.R'))

# 12 Fit and test the source-probability and magnitude Random Forest models
message('Step 12: Source-probability/magnitude model fitting...')
source(fs::path(DirRepo.ch4, 'workflows/12_SourceProp_MagnitudeModels.R'))

# 12b Model-performance figures (calibration, classification skill, variable
# importance, obs-vs-fitted magnitude) — depends only on 12's outputs, so it
# runs right after fitting rather than after the spatial upscaling step
message('Step 12b: Model-performance figures...')
source(fs::path(DirRepo.ch4, 'workflows/12b_Model_FIGURES_RF.R'))

# 12c Leave-one-site-out generalization test for the Stage 2 magnitude
# models — refits N+1 times internally (diagnostic only, does not touch the
# production model bundle 13 uses). Slower than the other steps; comment
# out if a quick re-run of the pipeline is all that's needed.
message('Step 12c: Leave-one-site-out generalization test...')
source(fs::path(DirRepo.ch4, 'workflows/12c_GeneralizationTest.R'))

# 12d Monthly class separability (validation EC vs GF classes, NEON class
# shares, Stage 1 OOB/LOSO skill) — supplement for the three-class Stage 1.
message('Step 12d: Monthly class separability supplement...')
source(fs::path(DirRepo.ch4, 'workflows/12d_Supp_MonthlyClassSeparability.R'))

# 13 Random Forest spatial upscaling (monthly, three flux-expression approaches)
# — applies the models 12 just fit to the global grid; does not fit anything itself
message('Step 13: RF spatial upscaling...')
source(fs::path(DirRepo.ch4, 'workflows/13_Global_SpatialUpscalingRF.R'))

# 14 Publication figures for RF spatial upscaling
message('Step 14: RF upscaling figures...')
source(fs::path(DirRepo.ch4, 'workflows/14_Global_SpatialUpscalingFiguresRF.R'))

# ── SUPPLEMENTAL ──────────────────────────────────────────────────────────────

# 15 Supplemental: flux-gradient method justification (canopy storage, footprint)
message('Step 15: Flux justification supplement...')
source(fs::path(DirRepo.ch4, 'workflows/15_Supp_FluxJustification.R'))

# 16 Supplemental: gap-fill flux-magnitude uncertainty analysis
message('Step 16: Gap-fill uncertainty supplement...')
source(fs::path(DirRepo.ch4, 'workflows/16_Supp_GapfillUncertainty.R'))

# 17 Supplemental: spatial budget uncertainty from systematic flux bias
message('Step 17: Budget uncertainty supplement...')
source(fs::path(DirRepo.ch4, 'workflows/17_Supp_BudgetUncertainty.R'))

# 18 No longer needed

# 19 Supplemental: NEON site representativeness vs. global upland ecosystems
message('Step 19: NEON representativeness supplement...')
source(fs::path(DirRepo.ch4, 'workflows/19_Supp_NEONRepresentativeness.R'))

# ── DEPRECATED (not run in main workflow — kept for reference) ────────────────
# Scripts below have been moved to workflows/depreciaded/
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/NEON.DriveScale.Analysis.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/NEON.30min.Gapfill.r'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/ERA-Upscaling.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/flow.DIEL.NEON.R'))
# source(fs::path(DirRepo.ch4,'workflows/13alt_Global_SpatialUpscalingMonthly.R'))  # non-RF version
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/NEON.StrongSink.DriverComparison.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/NEON.DIEL.Analysis2.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/NEON.MonthlySinkBehavior.Analysis.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/NEON.Supplementary.ModelDriverPlots.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/NEON.ConsistencyMagnitude.Analysis.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/NEON.TotalFlux.AnnualBudget.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/NEON.DIEL.SynthesisFigure.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/flow.climate.NEON.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/flow.soilmoisture.NEON.R'))
# source(fs::path(DirRepo.ch4,'workflows/depreciaded/flow.parms_results.R'))


