# Stage A configuration: NEON gradient-flux (GF) CH4 processing and the validation towers.
# Every value can be overridden with the environment variable named beside it, so the same file
# serves the Mac (server mounted at /Volumes/MaloneLab) and Bouchet (FG_ROOT on /nfs).
# Sourced by workflows/stageA/run_stageA.R before every step; steps read these globals.
#
# Inputs (read only):  <localdir>/NEON_GradientFlux_EDI_2021_2026_v3b/        per-site 9-min GF (v3b)
#                      <localdir>/NEON_GradientFlux_EDI_2021{08_202406,07_202608}_v3b/  storage flux
#                      <localdir>/NEON_GradientFlux_Data_Filter/SITES_One2One_AA_AW_2021_2026_v3b.RData
#                      <localdir>/Ameriflux_NEON field-sites.csv, canopy_commbined.csv,
#                      Soil_Biogeochem_RootBiomass.csv, metadata_validation.csv, Validation_Sites/
# Outputs:             <localdir.ch4>/  (default: a new METHANE_stageA_rerun folder, so a rerun never
#                      overwrites the production METHANE/ products that stages B and C read)

cfg_env <- function(var, default) { v <- Sys.getenv(var, ""); if (nzchar(v)) v else default }

localdir      <- cfg_env("LOCALDIR_FLUXGRADIENT", "/Volumes/MaloneLab/Research/FluxGradient")
localdir.ch4  <- cfg_env("LOCALDIR_CH4", file.path(localdir, "METHANE_stageA_rerun"))
production.ch4 <- cfg_env("PRODUCTION_CH4", file.path(localdir, "METHANE"))   # seeds only (see seed.files)
localdir.val  <- cfg_env("LOCALDIR_VAL", file.path(localdir, "Validation_Sites"))
localdir.smud <- cfg_env("LOCALDIR_SMUD", file.path(dirname(localdir), "SMUD"))

if (!exists("DirRepo.ch4")) DirRepo.ch4 <- cfg_env("DIRREPO_CH4", getwd())
# Two sibling repositories supply helper functions (Validation steps 02 and 02a):
DirRepo.eval  <- cfg_env("DIRREPO_EVAL", file.path(dirname(DirRepo.ch4), "lterwg-flux-gradient-eval"))
DirRepo       <- cfg_env("DIRREPO_FG",   file.path(dirname(DirRepo.ch4), "lterwg-flux-gradient"))

gf.dir         <- cfg_env("GF_DIR", file.path(localdir, "NEON_GradientFlux_EDI_2021_2026_v3b"))
storage.dir    <- file.path(localdir, c("NEON_GradientFlux_EDI_202108_202406_v3b",
                                        "NEON_GradientFlux_EDI_202407_202608_v3b"))
one2one.file   <- file.path(localdir, "NEON_GradientFlux_Data_Filter", "SITES_One2One_AA_AW_2021_2026_v3b.RData")
checkpoint.dir <- file.path(localdir.ch4, "checkpoints_v3b")

# Method settings used for the paper (03_NEON_EnsembleNoEC.R defaults, stated here so they are visible)
ccc.cut <- 0.45; min.windows <- 30; snr.min <- 3; despike.k <- 6

# Files that step 05 needs but that only step 00 (NEON soil-moisture download; needs NEON_TOKEN) makes.
# When step 00 is not run they are copied from the production folder into localdir.ch4.
seed.files <- c("Soildata_YearMon.Rdata")

upload.drive <- FALSE          # never upload to Google Drive from the pipeline
DnldFromGoogleDrive <- FALSE

metadata  <- read.csv(file.path(localdir, "Ameriflux_NEON field-sites.csv"))
site.list <- unique(metadata$Site_Id.NEON)

Sys.setenv(LOCALDIR_FLUXGRADIENT = localdir, LOCALDIR_CH4 = localdir.ch4, LOCALDIR_VAL = localdir.val,
           LOCALDIR_SMUD = localdir.smud, DIRREPO_CH4 = DirRepo.ch4)
