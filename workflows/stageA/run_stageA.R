#!/usr/bin/env Rscript
# Stage A entry script: NEON GF CH4 products (steps 01-07) and the validation towers (V01-V07).
#
#   Rscript workflows/stageA/run_stageA.R                     # NEON steps, then validation
#   Rscript workflows/stageA/run_stageA.R --part neon         # NEON only (or --part validation)
#   Rscript workflows/stageA/run_stageA.R --from 05           # resume at a step
#   Rscript workflows/stageA/run_stageA.R --only 06           # one step
#   Rscript workflows/stageA/run_stageA.R --site KONZ         # step 01 for one site (cluster array task)
#   Rscript workflows/stageA/run_stageA.R --soil              # also run 00 (NEON soil download; needs NEON_TOKEN)
#   Rscript workflows/stageA/run_stageA.R --downloads         # also run 10/11 (ERA5-Land, MODIS/WAD2M grids)
#   Rscript workflows/stageA/run_stageA.R --list              # print the steps and exit
# Paths: workflows/stageA/config_stageA.R (environment variables override it). Logs: <localdir.ch4>/logs_stageA/.
# Bouchet: bouchet/submit_stageA.sh.

args <- commandArgs(trailingOnly = TRUE)
opt  <- function(flag, default = NULL) { i <- match(flag, args); if (is.na(i)) default else args[i + 1] }
has  <- function(flag) flag %in% args

file.arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
DirRepo.ch4 <- if (length(file.arg)) normalizePath(file.path(dirname(file.arg), "..", "..")) else Sys.getenv("DIRREPO_CH4", getwd())
config.file <- file.path(DirRepo.ch4, "workflows", "stageA", "config_stageA.R")


W <- function(...) file.path(DirRepo.ch4, "workflows", ...)
neon <- list(
  list(id = "01",  file = W("03_NEON_EnsembleNoEC.R")),          # CH4 filter + despike (per site, then combine)
  list(id = "02",  file = W("02_NEON_SensorHeightPairs.R")),     # CH4 pairs = CO2 RSHPs
  list(id = "03",  file = W("03_NEON_EnsembleGapfill.R")),       # CH4 ensemble
  list(id = "04",  file = W("04_NEON_TotalFlux.R")),             # + storage = total flux
  list(id = "00",  file = W("00_NEON_UpdateSoilMoisture.R"),   optional = "--soil"),   # updates soil moisture in the 04 file
  list(id = "05",  file = W("05_NEON_FluxAnalysis.R")),          # 30-min, daily, annual products
  list(id = "06",  file = W("06_NEON_ERA5Gapfill.R")),           # ERA5-Land random-forest gap fill
  list(id = "06c", file = W("06c_NEON_SubsampleUncertainty.R")), # subsampling uncertainty, site classes
  list(id = "05b", file = W("05_NEON_FluxAnalysis.R")),          # 05 again so its tables use the 06c classes
  list(id = "06b", file = W("06b_NEON_DataCoverageFlags.R")),
  list(id = "07",  file = W("07_NEON_SiteMap.R")),               # Fig. 6; writes Val_canopy.csv for V02
  list(id = "09",  file = W("09_NEON_FLUXNETComparison.R")),     # writes OUTPUT/process_model_upland_CH4_uptake_values.csv (MeMo classes)
  list(id = "10",  file = W("10_Global_DownloadERA5Land.R"),      optional = "--downloads"),
  list(id = "11",  file = W("11_Global_DownloadMODIS_WAD2M.R"),   optional = "--downloads"))
val <- list(
  list(id = "V01", file = W("Validation", "01_VAL_FilterQC.R")),
  list(id = "V02", file = W("Validation", "02_VAL_SensorHeightPairs.R")),
  list(id = "V02a", file = c("workflows/Validation/flow.validation.storage.R", "workflows/Validation/VAL_StorageFlux_SinglePoint.R"), repo = "fg"),
  list(id = "V02b", file = W("Validation", "02b_VAL_TotalFlux.R")),
  list(id = "V05", file = W("Validation", "05_VAL_FluxAnalysis.R")),
  list(id = "V06", file = W("Validation", "06_VAL_ERA5Gapfill.R")),
  list(id = "V07", file = W("Validation", "07_VAL_Supplement.R")))   # Supp. Figs 4-7, Tables 2-5

part  <- opt("--part", "all")
steps <- switch(part, neon = neon, validation = val, all = c(neon, val), stop("--part must be neon, validation or all"))
steps <- Filter(function(s) is.null(s$optional) || has(s$optional), steps)
ids   <- vapply(steps, `[[`, "", "id")
if (has("--list")) { for (s in steps) cat(sprintf("%-5s %s\n", s$id, paste(basename(s$file), collapse = " + "))); quit(save = "no") }
if (!is.null(opt("--only"))) steps <- steps[ids == opt("--only")]
if (!is.null(opt("--from"))) { k <- match(opt("--from"), ids); if (is.na(k)) stop("unknown step ", opt("--from")); steps <- steps[k:length(steps)] }
if (!length(steps)) stop("no steps selected")

suppressPackageStartupMessages({ library(tidyverse); library(data.table); library(ggplot2); library(ggpubr); library(sf) })
source(config.file)
dir.create(localdir.ch4, recursive = TRUE, showWarnings = FALSE); dir.create(checkpoint.dir, showWarnings = FALSE)
logdir <- file.path(localdir.ch4, "logs_stageA"); dir.create(logdir, showWarnings = FALSE)
writeLines(c(format(Sys.time()), capture.output(sessionInfo())), file.path(logdir, "environment.txt"))

site.mode <- opt("--site")
for (s in steps) {
  source(config.file)                               # restore the globals each step expects
  if (s$id == "01") {
    sites.run <- site.mode; noec.checkpoint.only <- !is.null(site.mode)
  } else if (!is.null(site.mode)) next                # --site runs only the per-site part of 01
  if (s$id == "05" && !has("--soil"))
    for (f in seed.files) if (!file.exists(file.path(localdir.ch4, f)))
      stopifnot(file.copy(file.path(production.ch4, f), file.path(localdir.ch4, f)))
  if (startsWith(s$id, "V")) localdir.ch4 <- localdir.val   # validation scripts read and write in Validation_Sites
  setwd(localdir.ch4)
  files <- if (identical(s$repo, "fg")) file.path(DirRepo, s$file) else s$file
  message("=== ", s$id, " start ", format(Sys.time()))
  t0 <- Sys.time()
  for (f in files) source(f, echo = FALSE)
  if (s$id == "V01") for (nm in c("SITEval_DATA_FILTERED", "SITESval_MBR_9min_FILTER", "SITESval_AE_9min_FILTER", "SITESval_WP_9min_FILTER"))
    save(list = nm, file = file.path(localdir.val, paste0(sub("^SITEval_DATA_FILTERED$", "SITEval_DATA_FILTERED_CH4", sub("_FILTER$", "_FILTER_CH4", nm)), ".Rdata")))
  cat(sprintf("%s ok %.1f min %s\n", s$id, as.numeric(difftime(Sys.time(), t0, units = "mins")), format(Sys.time())),
      file = file.path(logdir, "STATUS.txt"), append = TRUE)
  message("=== ", s$id, " done")
}
