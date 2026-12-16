# 06c_NEON_SubsampleUncertainty.R
# ─────────────────────────────────────────────────────────────────────────────
# Site-specific uncertainty of monthly and annual CH4 budgets from each NEON
# site's OWN data (no validation-tower band), by resampling:
#
#   Observed part  — day-block bootstrap of the site-month's observed
#                    half-hours (how representative the observed days are of
#                    the month). Months with < 3 observed days borrow
#                    day-to-day variability from the same site and season.
#   Gap-filled part — month-block bootstrap of the site's ERA5-RF out-of-bag
#                    residuals (mean residual of each well-observed month,
#                    >= 48 observed half-hours; centred), i.e. how far the
#                    gap-fill can be off for a whole month at this site. Sites
#                    with < 3 such months borrow the ecosystem-type pool.
#
#   monthly mean_b = f_obs * (obs_mean + d_obs_b) + (1 - f_obs) * (pred_mean + d_res_b)
#   monthly budget_b = monthly mean_b * n_halfhours
#
# Monthly class: 95% interval > 0 -> Weak-source; < 0 -> Weak-sink; otherwise
# Fluctuating (net exchange not distinguishable from zero / mixed sign).
# Site class: the mean annual budget, resampling both years (interannual
# variability) and each year's monthly draws; same rule.
#
# Inputs (METHANE/OUTPUT): NEON_ERA5_gapfilled_30min.csv.gz,
#   NEON_ERA5_halfhour_oob_residuals.csv.gz, NEON_ERA5_gapfilled_annual_budget_by_year.csv,
#   NEON_ERA5_gapfilled_mean_annual_budget.csv (06)
# Outputs: NEON_site_month_uncertainty.csv, NEON_site_annual_uncertainty.csv;
#   era5_annual_behavior in NEON_ERA5_gapfilled_mean_annual_budget.csv is
#   replaced by the subsampling class (year-sign class kept as *_yearsign).
# ─────────────────────────────────────────────────────────────────────────────

library(data.table)
if (!exists("localdir"))     localdir     <- Sys.getenv("LOCALDIR_FLUXGRADIENT", "/Volumes/MaloneLab/Research/FluxGradient")
if (!exists("localdir.ch4")) localdir.ch4 <- file.path(localdir, "METHANE")
setwd(localdir.ch4)
B <- as.integer(Sys.getenv("CH4_UNC_B", "500"))
set.seed(606)
lv <- c("Weak-sink", "Fluctuating", "Weak-source")
cls <- function(lwr, upr) factor(ifelse(lwr > 0, "Weak-source", ifelse(upr < 0, "Weak-sink", "Fluctuating")), levels = lv)

gf <- fread("OUTPUT/NEON_ERA5_gapfilled_30min.csv.gz",
            select = c("SITE_ID", "Year", "month", "Date", "season", "EcoType",
                       "CH4_mgC_30min", "observed_flux", "gapfilled_CH4_mgC_30min"))
gf[, obs := as.logical(observed_flux) & is.finite(CH4_mgC_30min)]
gf[, Date := as.IDate(substr(as.character(Date), 1, 10))]

# Month table
mt <- gf[, .(EcoType = EcoType[1], season = season[1], n_hh = .N, n_obs = sum(obs),
             budget_gC = sum(gapfilled_CH4_mgC_30min, na.rm = TRUE) / 1000),
         by = .(SITE_ID, Year, month)]
mt[, f_obs := n_obs / n_hh]

# Observed day blocks (sum, count)
dd <- gf[obs == TRUE, .(S = sum(CH4_mgC_30min), c = .N), by = .(SITE_ID, Year, month, season, Date)]
dd[, day_mean := S / c]
# Site-season day pool, centred: deviations of day means from their site-season mean
pool_day <- dd[, .(dev = day_mean - weighted.mean(day_mean, c)), by = .(SITE_ID, season)]

# Residual month blocks
rs <- fread("OUTPUT/NEON_ERA5_halfhour_oob_residuals.csv.gz")
rm_ <- rs[is.finite(residual_site), .(r = mean(residual_site), n = .N), by = .(SITE_ID, Year, month)][n >= 48]
rm_ <- merge(rm_, unique(mt[, .(SITE_ID, EcoType)]), by = "SITE_ID")
rm_[, r_site_c := r - mean(r), by = SITE_ID]
rm_[, r_eco_c := r - mean(r), by = EcoType]
site_pool <- split(rm_$r_site_c, rm_$SITE_ID)
eco_pool  <- split(rm_$r_eco_c,  rm_$EcoType)
res_pool_for <- function(site, eco) {
  p <- site_pool[[site]]; if (length(p) >= 3) return(p)
  p <- eco_pool[[eco]];   if (length(p) >= 3) return(p)
  unlist(eco_pool)
}

dd_split   <- split(dd, by = c("SITE_ID", "Year", "month"), keep.by = FALSE)
pool_split <- split(pool_day$dev, paste(pool_day$SITE_ID, pool_day$season))

message(sprintf("Subsampling uncertainty: %d site-months, B = %d", nrow(mt), B))
draws <- matrix(0, nrow(mt), B)   # deltas of the monthly budget (g C m-2 month-1)
for (i in seq_len(nrow(mt))) {
  m <- mt[i]
  key <- paste(m$SITE_ID, m$Year, m$month, sep = ".")
  d_obs <- numeric(B)
  if (m$n_obs > 0) {
    days <- dd_split[[key]]
    if (!is.null(days) && nrow(days) >= 3) {
      mu <- sum(days$S) / sum(days$c)
      d_obs <- vapply(seq_len(B), function(b) { j <- sample.int(nrow(days), replace = TRUE)
        sum(days$S[j]) / sum(days$c[j]) - mu }, numeric(1))
    } else {
      pd <- pool_split[[paste(m$SITE_ID, m$season)]]
      nd <- max(1L, if (is.null(days)) 1L else nrow(days))
      if (length(pd) >= 3) d_obs <- vapply(seq_len(B), function(b) mean(sample(pd, nd, replace = TRUE)), numeric(1))
    }
  }
  rp <- res_pool_for(m$SITE_ID, m$EcoType)
  d_res <- sample(rp, B, replace = TRUE)
  d_mean <- m$f_obs * d_obs + (1 - m$f_obs) * d_res          # mg C m-2 30min-1
  draws[i, ] <- d_mean * m$n_hh / 1000                       # g C m-2 month-1
}

q <- t(apply(draws, 1, quantile, c(0.025, 0.975)))
mt[, `:=`(lwr_gC = budget_gC + q[, 1], upr_gC = budget_gC + q[, 2], se_gC = apply(draws, 1, sd))]
mt[, exchange_class := cls(lwr_gC, upr_gC)]
fwrite(mt, "OUTPUT/NEON_site_month_uncertainty.csv")
message("Monthly classes: ", paste(names(table(mt$exchange_class)), table(mt$exchange_class), sep = "=", collapse = ", "))

# Annual and site-mean intervals, aligned with step 06's annual budgets
ann <- fread("OUTPUT/NEON_ERA5_gapfilled_annual_budget_by_year.csv")
ann <- ann[, .(SITE_ID, Year, annual_budget_gC_m2_yr)]
mt[, row := .I]
ann_draws <- lapply(seq_len(nrow(ann)), function(k) {
  r <- mt[SITE_ID == ann$SITE_ID[k] & Year == ann$Year[k], row]
  if (length(r)) colSums(draws[r, , drop = FALSE]) else rep(0, B)
})
ann_d <- do.call(rbind, ann_draws)
qa <- t(apply(ann_d, 1, quantile, c(0.025, 0.975)))
ann[, `:=`(lwr_gC = annual_budget_gC_m2_yr + qa[, 1], upr_gC = annual_budget_gC_m2_yr + qa[, 2])]
ann[, annual_class := cls(lwr_gC, upr_gC)]

site <- ann[, {
  idx <- .I; ny <- length(idx)
  sb <- vapply(seq_len(B), function(b) { j <- idx[sample.int(ny, ny, replace = TRUE)]
    mean(ann$annual_budget_gC_m2_yr[j] + ann_d[cbind(j, b)]) }, numeric(1))
  .(n_years = ny, mean_annual_gC = mean(annual_budget_gC_m2_yr),
    site_lwr_gC = quantile(sb, 0.025), site_upr_gC = quantile(sb, 0.975),
    n_years_source = sum(annual_class == "Weak-source"), n_years_sink = sum(annual_class == "Weak-sink"))
}, by = SITE_ID]
site[, site_class := cls(site_lwr_gC, site_upr_gC)]
fwrite(ann,  "OUTPUT/NEON_site_year_uncertainty.csv")
fwrite(site, "OUTPUT/NEON_site_annual_uncertainty.csv")
message("Site classes: ", paste(names(table(site$site_class)), table(site$site_class), sep = "=", collapse = ", "))

# Replace the site class used by 05/08/09/16 figures and tables
mb <- fread("OUTPUT/NEON_ERA5_gapfilled_mean_annual_budget.csv")
if (!"era5_annual_behavior_yearsign" %in% names(mb)) mb[, era5_annual_behavior_yearsign := era5_annual_behavior]
mb[, c("era5_annual_behavior", "site_lwr_gC_m2_yr", "site_upr_gC_m2_yr", "sign_offset_band_gC_m2_yr", "within_offset_band") := NULL]
mb <- merge(mb, site[, .(SITE_ID, era5_annual_behavior = as.character(site_class),
                         site_lwr_gC_m2_yr = site_lwr_gC, site_upr_gC_m2_yr = site_upr_gC)],
            by = "SITE_ID", all.x = TRUE)
mb[, class_method := "subsampling 95% interval of mean annual budget (06c)"]
fwrite(mb, "OUTPUT/NEON_ERA5_gapfilled_mean_annual_budget.csv")
print(site[order(mean_annual_gC)])
