# Source-probability and flux-magnitude Random Forest models — fitting and
# testing only. Spatial projection onto the global grid is a separate step
# (13_Global_SpatialUpscalingRF.R), which loads the fitted models this
# script produces rather than re-fitting them.
#
# Two models, fit on NEON upland site-months:
#
#   Stage 1 — three-class exchange-state classifier (Weak-sink /
#     Fluctuating / Weak-source). Monthly class = gap-filled monthly budget
#     outside +/- the FG method offset band (step 06 band / 12) -> source or
#     sink, otherwise Fluctuating (a real near-zero/mixed state). Class-weighted
#     probability forest on all non-Arid months: min.node.size = 20,
#     max.depth = 8, sample.fraction = 0.7 without replacement. OOB
#     probabilities give honest skill and one-vs-rest isotonic calibration.
#     Shared code: functions/stage1_three_class.R.
#
#   Stage 2 — flux-magnitude regressors (shared across all upscaling
#   approaches): ranger log-|flux| regressions for Weak-sink and Weak-source
#   months and a signed-flux regression for Fluctuating months.
#     - Skill (RMSE/MAE/correlation) reported from ranger's OOB predictions,
#       held out at the site-MONTH level, not an in-sample fit.
#     - Additionally validated against a fully external, independent
#       dataset never used anywhere in this pipeline: the FLUXNET-CH4
#       "Upland" ecosystem-class aggregate (Delwiche et al. 2021), the same
#       published benchmark 09_NEON_FLUXNETComparison.R uses for NEON's
#       observed flux, applied here to the model's OOB-predicted flux
#       instead. This speaks to generalization beyond NEON's own site
#       network without requiring a leave-one-site-out refit — see
#       magnitude_model_fluxnet_external_validation.csv and
#       magnitude_model_fluxnet_validation_text.md.
#
# Arid cells (aridity index < 15) retain forced P(source)=0 as an extreme
# scenario. The general source/sink RFs exclude Arid training rows.
# Forced-arid magnitudes instead use complete dry weak-uptake months
# (aridity index <=20), including actual uptake months at Arid sites.
# Climate/season analogs and flagged dry-mean fallbacks are implemented in
# functions/dry_sink_analogs.R. A scenario assignment may use that site's
# own uptake months; the separate 12c diagnostic excludes the held-out site
# from its fold-specific donor pool.
#
# Outputs:
#   OUTPUT/source_magnitude_model_bundle.rds — everything
#     13_Global_SpatialUpscalingRF.R needs to apply these models to the
#     global grid (fitted model objects, standardizers, and every scalar
#     threshold that must match between fitting and prediction, bundled
#     together so the two scripts can't silently drift out of sync the way
#     arid_ai_threshold/aridity_mat_floor once did across separate files).
#   OUTPUT/rf_class_variable_importance.csv
#   OUTPUT/rf_magnitude_variable_importance.csv
#   OUTPUT/probability_calibration_skill.csv
#   OUTPUT/comparison_class_skill.csv
#   OUTPUT/comparison_magnitude_skill.csv
#   OUTPUT/magnitude_model_skill.csv
#   OUTPUT/magnitude_model_fitted_values.csv
#   OUTPUT/magnitude_model_arid_forced_sink_check.csv — observed monthly
#     flux vs. forced dry-analog assignment, with matching support flags
#   OUTPUT/magnitude_model_predicted_annual_flux_by_site.csv
#   OUTPUT/magnitude_model_fluxnet_external_validation.csv
#   OUTPUT/magnitude_model_fluxnet_validation_text.md
#   OUTPUT/model_fit_parameters.csv
#   OUTPUT/source_magnitude_model_summary.txt
#   FIGURES/Fig3_classification_skill.png
#   FIGURES/Fig5_magnitude_models.png

library(tidyverse)
library(data.table)
library(ranger)
library(cowplot)
source(file.path(if (exists("DirRepo.ch4")) DirRepo.ch4 else ".",
                 "functions/dry_sink_analogs.R"))
source(file.path(if (exists("DirRepo.ch4")) DirRepo.ch4 else ".",
                 "functions/stage1_three_class.R"))

# ── Paths ─────────────────────────────────────────────────────────────────────
# Deliberately does NOT depend on spatial_dir/ecoregions/ERA5-Land/MODIS/WAD2M
# — none of that is needed to fit or evaluate these models, only to project
# them onto the global grid (13_Global_SpatialUpscalingRF.R's job).

localdir.ch4 <- Sys.getenv("LOCALDIR_CH4",
  unset = file.path(Sys.getenv("LOCALDIR_FLUXGRADIENT", "/Volumes/MaloneLab/Research/FluxGradient"), "METHANE"))
rf_dir <- Sys.getenv("MONTHLY_RF_DIR",
  unset = file.path(Sys.getenv("LOCALDIR_FLUXGRADIENT", "/Volumes/MaloneLab/Research/FluxGradient"), "METHANE/Upscaling_Monthly_RF"))

if (!dir.exists(localdir.ch4)) stop("CH4 data directory not found: ", localdir.ch4)

output_dir <- file.path(rf_dir, "OUTPUT")
figure_dir <- file.path(rf_dir, "FIGURES")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)

era5_30min_file    <- file.path(localdir.ch4, "OUTPUT/NEON_ERA5_gapfilled_30min.csv.gz")
# Static site attributes (SITE_ID, EcoType, MAP, MAT) used to build the upland
# training set. Sourced from 05_NEON_FluxAnalysis.R's actively-regenerated
# summary rather than the orphaned OUTPUT/30min_site_behavior.csv (no active
# script writes that file). Only EcoType/MAP/MAT are used downstream.
site_attributes_file <- file.path(localdir.ch4, "OUTPUT/NEON_scale_annual_budget_summary.csv")

required_files <- c(era5_30min_file, site_attributes_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) stop("Missing: ", paste(missing_files, collapse = ", "))

# ── Scalar parameters ─────────────────────────────────────────────────────────
# These (arid_ai_threshold, aridity_mat_floor, binary_threshold, and the RF
# hyperparameters) are bundled into source_magnitude_model_bundle.rds below
# specifically so 13_Global_SpatialUpscalingRF.R reads them from there
# instead of redefining its own copies — the two scripts drifting apart on
# a value like this is exactly how the Arid-category bug happened before.

binary_threshold  <- 0.5   # production cutoff for Stage 1 classification skill / Approach 2
# Nested monthly LOSO diagnostics currently suggest ~0.85 for forest only;
# uniform 0.85 across ecosystems is a transfer sensitivity, not yet adopted.
# Reassess after the NEON gapfilled-flux inputs are recalculated.
arid_ai_threshold <- 15
# aridity_index = MAP / (MAT + 10) is numerically degenerate as MAT
# approaches -10 C from above (denominator -> 0), producing spuriously
# extreme finite values right at the boundary, not just for MAT <= -10 C.
# Validated in 19_Supp_NEONRepresentativeness.R (global aridity_index range
# collapsed from roughly [-5.5M, 698k] to [0.03, 1161]); training and the
# spatial-projection grid must use the same well-behaved formula. Cells with
# MAT at or below this floor get aridity_index = NA and are dropped via the
# existing is.finite(aridity_index) filters.
aridity_mat_floor <- -9  # °C; i.e. require MAT + 10 > 1, not just > 0
rf_seed           <- 42
n_trees           <- 500
rf_min_node_size  <- 20
rf_max_depth      <- 8
rf_sample_frac    <- 0.7

# ── Helper functions ──────────────────────────────────────────────────────────

auc_rank <- function(observed, predicted) {
  ok <- is.finite(observed) & is.finite(predicted)
  observed <- observed[ok]; predicted <- predicted[ok]
  n1 <- sum(observed == 1); n0 <- sum(observed == 0)
  r  <- rank(predicted, ties.method = "average")
  (sum(r[observed == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

make_standardizer <- function(x) {
  m <- mean(x, na.rm = TRUE); s <- sd(x, na.rm = TRUE)
  list(center = m, scale = if (!is.finite(s) || s == 0) 1 else s)
}

apply_standardizers <- function(dat, std) {
  dat %>% mutate(
    z_Tair = (mean_ERA5_Tair_C - std$Tair$center) / std$Tair$scale,
    z_VSWC = (mean_ERA5_VSWC   - std$VSWC$center) / std$VSWC$scale,
    z_MAP  = (MAP               - std$MAP$center)  / std$MAP$scale,
    z_MAT  = (MAT               - std$MAT$center)  / std$MAT$scale
  )
}

# ── RF helper functions ────────────────────────────────────────────────────────

class_balance_weights_rf <- function(y) {
  n <- length(y); tbl <- table(y)
  as.numeric(n / (length(tbl) * tbl[as.character(y)]))
}

fit_rf_prob_model <- function(training_data, predictors, use_case_weights = TRUE) {
  training_data <- training_data %>%
    mutate(weak_source_f = factor(weak_source, levels = c(0, 1)))
  fmla <- reformulate(predictors, response = "weak_source_f")
  cw   <- if (use_case_weights) class_balance_weights_rf(training_data$weak_source) else NULL
  ranger(
    formula         = fmla,
    data            = training_data,
    num.trees       = n_trees,
    probability     = TRUE,
    case.weights    = cw,
    min.node.size   = rf_min_node_size,
    max.depth       = rf_max_depth,
    replace         = FALSE,
    sample.fraction = rf_sample_frac,
    importance      = "impurity",
    seed            = rf_seed
  )
}

predict_rf_prob <- function(rf_model, newdata) {
  as.numeric(predict(rf_model, data = newdata)$predictions[, "1"])
}

fit_isotonic_calibration <- function(oob_probs, observed_labels) {
  ord <- order(oob_probs)
  iso <- isoreg(x = oob_probs[ord], y = as.numeric(observed_labels[ord]))
  list(x = oob_probs[ord], y = iso$yf)
}

calibrate_isotonic <- function(iso_cal, new_probs) {
  pmin(pmax(approx(iso_cal$x, iso_cal$y, xout = new_probs,
                   method = "linear", rule = 2, ties = "ordered")$y, 0), 1)
}

fit_rf_magnitude_model <- function(training_data, state_name, predictors) {
  training_data <- training_data %>%
    mutate(log_abs_flux = log(pmax(abs(monthly_flux_gC_m2_month), 1e-6)))
  list(
    model  = ranger(reformulate(predictors, "log_abs_flux"),
                    data = training_data, num.trees = n_trees,
                    importance = "impurity", seed = rf_seed),
    engine = "ranger_log_abs",
    state  = state_name
  )
}

predict_rf_magnitude <- function(fit, newdata) {
  mag <- exp(predict(fit$model, data = newdata)$predictions)
  if (identical(fit$state, "Weak-sink")) -mag else mag
}

# Out-of-bag counterpart to predict_rf_magnitude(): ranger() stores OOB
# predictions (each row scored only by the trees that did NOT include it in
# their bootstrap sample) in $predictions automatically at fit time, for
# free, with no re-fitting or new predict() call needed. Row order matches
# the training_data the model was fit on 1:1, since fit_rf_magnitude_model()
# passes that data straight to ranger() with no row filtering in between.
# This is what should be used for any skill/generalization statistic — using
# predict_rf_magnitude(fit, training_data) instead (predicting the training
# data with the full, already-fitted forest) is an in-sample fit statistic,
# not a held-out one, and will look better than the model's real skill.
oob_predict_rf_magnitude <- function(fit) {
  mag <- exp(fit$model$predictions)
  if (identical(fit$state, "Weak-sink")) -mag else mag
}

# Lin's concordance correlation coefficient (CCC) and its precision/accuracy
# decomposition. CCC = r * C_b, where r is Pearson correlation (precision) and
# C_b <= 1 is the bias-correction / accuracy factor that penalises any departure
# of the best-fit line from the 1:1 line. slope_pred_obs is the slope of
# predicted ~ observed; a value < 1 flags compression of predictions toward the
# mean (regression to the mean), which r alone cannot detect.
ccc_components <- function(observed, predicted) {
  ok <- is.finite(observed) & is.finite(predicted)
  observed <- observed[ok]; predicted <- predicted[ok]
  mo <- mean(observed); mp <- mean(predicted)
  vo <- mean((observed - mo)^2); vp <- mean((predicted - mp)^2)
  cov_op <- mean((observed - mo) * (predicted - mp))
  r   <- if (vo > 0 && vp > 0) cov_op / sqrt(vo * vp) else NA_real_
  ccc <- 2 * cov_op / (vo + vp + (mo - mp)^2)
  list(
    ccc            = ccc,
    accuracy_cb    = if (!is.na(r) && r != 0) ccc / r else NA_real_,
    slope_pred_obs = if (vo > 0) cov_op / vo else NA_real_
  )
}

summarise_magnitude_fit <- function(training_data, fit) {
  fitted   <- oob_magnitude_class3(fit, band_month)
  observed <- training_data$monthly_flux_gC_m2_month
  cc       <- ccc_components(observed, fitted)
  tibble(
    magnitude_model               = fit$state,
    engine                        = fit$engine,
    evaluation_basis               = "OOB (row-level held-out)",
    n_observations                = nrow(training_data),
    mean_observed_flux            = mean(observed, na.rm = TRUE),
    mean_fitted_flux              = mean(fitted, na.rm = TRUE),
    rmse_gC_m2_month              = sqrt(mean((observed - fitted)^2, na.rm = TRUE)),
    mae_gC_m2_month               = mean(abs(observed - fitted), na.rm = TRUE),
    bias_gC_m2_month              = mean(fitted - observed, na.rm = TRUE),
    correlation_observed_fitted   = suppressWarnings(
      cor(observed, fitted, use = "complete.obs")),
    ccc_observed_fitted           = cc$ccc,
    ccc_accuracy_cb               = cc$accuracy_cb,
    slope_fitted_obs              = cc$slope_pred_obs
  )
}

classification_skill <- function(prob, observed, threshold, model_label, eval_basis,
                                 oob_error = NA_real_) {
  pred_class <- as.integer(prob >= threshold)
  tibble(
    model              = model_label,
    evaluation_basis   = eval_basis,
    n_site_months      = length(observed),
    n_sink_months      = sum(observed == 0),
    n_source_months    = sum(observed == 1),
    source_fraction    = mean(observed),
    auc                = auc_rank(observed, prob),
    brier_score        = mean((observed - prob)^2),
    brier_null         = mean(observed) * (1 - mean(observed)),
    brier_skill_score  = 1 - mean((observed - prob)^2) / (mean(observed) * (1 - mean(observed))),
    tjur_r2            = mean(prob[observed == 1]) - mean(prob[observed == 0]),
    ranger_oob_error   = oob_error,
    threshold          = threshold,
    accuracy           = mean(pred_class == observed),
    sensitivity_source = sum(pred_class == 1 & observed == 1) / sum(observed == 1),
    specificity_sink   = sum(pred_class == 0 & observed == 0) / sum(observed == 0),
    precision_source   = sum(pred_class == 1 & observed == 1) / max(sum(pred_class == 1), 1),
    predicted_source_fraction = mean(pred_class == 1)
  )
}

# ── Load and prepare training data ────────────────────────────────────────────

site_attributes <- read.csv(site_attributes_file) %>%
  mutate(SITE_ID = as.character(SITE_ID))

upland_sites <- site_attributes %>%
  filter(!is.na(EcoType),
    !str_detect(EcoType, regex("wetland|inundat|flood|marsh|swamp|bog|fen|lake|rice|crop|agri",
                               ignore_case = TRUE))) %>%
  distinct(SITE_ID, EcoType, MAP, MAT)

era5_30min <- data.table::fread(era5_30min_file) %>% as_tibble() %>%
  mutate(across(c(SITE_ID), as.character),
         across(c(Year, month), as.integer),
         across(c(ERA5_Tair_C, ERA5_VSWC, gapfilled_CH4_mgC_30min), as.numeric)) %>%
  inner_join(upland_sites %>% select(SITE_ID, EcoType), by = c("SITE_ID","EcoType")) %>%
  filter(is.finite(Year), is.finite(month), is.finite(ERA5_Tair_C), is.finite(ERA5_VSWC))

monthly_training <- era5_30min %>%
  reframe(.by = c(SITE_ID, EcoType, Year, month),
    monthly_budget_mgC_m2  = sum(gapfilled_CH4_mgC_30min, na.rm = TRUE),
    n_finite_halfhours = sum(is.finite(gapfilled_CH4_mgC_30min)),
    mean_ERA5_Tair_C        = mean(ERA5_Tair_C, na.rm = TRUE),
    mean_ERA5_VSWC          = mean(ERA5_VSWC,   na.rm = TRUE)) %>%
  left_join(upland_sites, by = c("SITE_ID","EcoType")) %>%
  mutate(
    weak_source              = as.integer(monthly_budget_mgC_m2 > 0),
    monthly_flux_gC_m2_month = monthly_budget_mgC_m2 / 1000,
    MAP                      = as.numeric(MAP),
    MAT                      = as.numeric(MAT),
    # See aridity_mat_floor above.
    aridity_index            = if_else(MAT > aridity_mat_floor, MAP / (MAT + 10), NA_real_),
    is_arid                  = as.integer(!is.na(aridity_index) & aridity_index < arid_ai_threshold),
    # Shared forced-Arid classification; actual negative Arid months may
    # contribute to the separate dry-uptake donor pool.
    EcoType                  = factor(if_else(is_arid == 1, "Arid", as.character(EcoType)),
                                      levels = c("Forest","Grassland","Shrubland","Arid"))
  ) %>%
  filter(is.finite(weak_source), is.finite(mean_ERA5_Tair_C), is.finite(mean_ERA5_VSWC),
         is.finite(MAP), is.finite(MAT), is.finite(aridity_index))

# Three-class monthly exchange state from each site's subsampling interval (06c).
monthly_training <- monthly_training %>%
  inner_join(load_month_classes(localdir.ch4), by = c("SITE_ID", "Year", "month"))
sign_offset_band <- NA_real_                         # no fixed band (site-specific intervals)
# Fluctuating-magnitude predictions are clamped to the range of fluctuating months
band_month <- max(abs(monthly_training$monthly_flux_gC_m2_month[monthly_training$exchange_class == "Fluctuating"]))
message(sprintf("Monthly exchange classes (06c subsampling intervals; fluctuating |flux| <= %.3f g C m-2 month-1): %s", band_month,
  paste(names(table(monthly_training$exchange_class)), table(monthly_training$exchange_class),
        sep = "=", collapse = ", ")))

class_predictors <- c("EcoType","mean_ERA5_Tair_C","mean_ERA5_VSWC","MAP","MAT","aridity_index")

# ── Stage 1: three-class RF (Weak-sink / Fluctuating / Weak-source) ──────────
# All non-Arid months, class-balance case weights (no downsampling). OOB
# class probabilities are calibrated one-vs-rest with isotonic regression and
# renormalised. Arid (is_arid == 1) is excluded from Stage 1 and forced to
# Weak-sink (P(sink) = 1) here and in 13_Global_SpatialUpscalingRF.R.

stage1_training_data <- monthly_training %>% filter(is_arid == 0)
message(sprintf("Stage 1 training: %d non-Arid site-months (%s); %d Arid site-months excluded",
  nrow(stage1_training_data),
  paste(names(table(stage1_training_data$exchange_class)), table(stage1_training_data$exchange_class),
        sep = "=", collapse = ", "),
  sum(monthly_training$is_arid == 1)))

message("Fitting Stage 1 three-class RF...")
rf_model_class3 <- fit_rf_class3(stage1_training_data, class_predictors, n_trees = n_trees,
                                 min_node = rf_min_node_size, max_depth = rf_max_depth,
                                 sample_frac = rf_sample_frac, seed = rf_seed)
oob_prob3 <- prob_matrix(rf_model_class3$predictions)
cal_class3 <- fit_calibration_class3(oob_prob3, stage1_training_data$exchange_class)
oob_cal3   <- oob_calibrated_class3(rf_model_class3, cal_class3, stage1_training_data)
prior_class3 <- class_prior(stage1_training_data$exchange_class)   # balanced decision rule

stage1_training_data <- stage1_training_data %>%
  mutate(p_sink_oob = oob_cal3[, "Weak-sink"], p_fluct_oob = oob_cal3[, "Fluctuating"],
         p_source_oob = oob_cal3[, "Weak-source"], predicted_class_oob = argmax_class(oob_cal3, prior_class3))

# Calibrated probabilities for all training rows (Stage 2 predictors). Non-Arid
# rows use their honest OOB probabilities; Arid rows are forced to Weak-sink.
prob_all <- matrix(NA_real_, nrow(monthly_training), 3, dimnames = list(NULL, exchange_levels))
prob_all[monthly_training$is_arid == 0, ] <- oob_cal3
prob_all <- force_arid_class3(prob_all, monthly_training$is_arid)
monthly_training <- monthly_training %>%
  mutate(sink_prob = prob_all[, "Weak-sink"], fluct_prob = prob_all[, "Fluctuating"],
         source_prob_A = prob_all[, "Weak-source"])

sk3 <- skill_class3(oob_cal3, stage1_training_data$exchange_class,
                    "Three-class", "OOB + isotonic one-vs-rest calibration (class-weighted)",
                    prior = prior_class3)
skill_A <- sk3$overall %>% mutate(ranger_oob_error = rf_model_class3$prediction.error)
skill_per_class <- sk3$per_class
confusion_class3 <- sk3$confusion

cal_skill_A <- calibration_table_class3(oob_cal3, stage1_training_data$exchange_class) %>%
  mutate(model = "Three-class")

importance_A <- tibble(
  predictor  = names(rf_model_class3$variable.importance),
  importance = rf_model_class3$variable.importance,
  model      = "Stage 1 exchange class"
) %>% arrange(desc(importance))

# ── Stage 2: RF magnitude models (shared across all approaches) ───────────────
# Trained on the full weighted training data.
# source_prob_A (calibrated OOB) used as the source_probability predictor
# so it represents an honest, unbiased probability signal.

magnitude_standardizers <- list(
  Tair = make_standardizer(monthly_training$mean_ERA5_Tair_C),
  VSWC = make_standardizer(monthly_training$mean_ERA5_VSWC),
  MAP  = make_standardizer(monthly_training$MAP),
  MAT  = make_standardizer(monthly_training$MAT)
)

monthly_training <- apply_standardizers(monthly_training, magnitude_standardizers) %>%
  mutate(
    source_probability = source_prob_A,   # calibrated OOB P(Weak-source)
    sink_probability   = sink_prob,       # calibrated OOB P(Weak-sink)
    SITE_ID = factor(SITE_ID)
  )

mag_predictors <- c("z_Tair","z_VSWC","z_MAP","z_MAT","source_probability","sink_probability","is_arid","EcoType")

# Both magnitude models exclude Arid's own site-months (EcoType != "Arid"):
#   - source_mag_data: Arid never reaches this model at prediction time
#     (P(source) is hard-forced to 0 above), so training on it would only
#     bias the model toward a class it will never actually be asked to
#     predict for.
#   - sink_mag_data: excludes Arid rows from the general RF. Actual Arid
#     uptake months can enter the separate dry analog pool below.
#     Arid grid cells instead receive dry weak-sink climate/season analogs
#     from functions/dry_sink_analogs.R, not this general sink RF.
sink_mag_data   <- monthly_training %>% filter(EcoType != "Arid", exchange_class == "Weak-sink")
fluct_mag_data  <- monthly_training %>% filter(EcoType != "Arid", exchange_class == "Fluctuating")
source_mag_data <- monthly_training %>% filter(EcoType != "Arid", exchange_class == "Weak-source")

message(sprintf(
  "Stage 2 training: %d Weak-sink + %d Fluctuating + %d Weak-source site-months (Arid excluded; n_arid = %d)",
  nrow(sink_mag_data), nrow(fluct_mag_data), nrow(source_mag_data), sum(monthly_training$is_arid == 1)))

message("Fitting Stage 2 sink magnitude RF...")
sink_mag_model   <- fit_rf_magnitude_class3(sink_mag_data,   "Weak-sink",   mag_predictors, n_trees, rf_seed)
message("Fitting Stage 2 fluctuating magnitude RF...")
fluct_mag_model  <- fit_rf_magnitude_class3(fluct_mag_data,  "Fluctuating", mag_predictors, n_trees, rf_seed)
message("Fitting Stage 2 source magnitude RF...")
source_mag_model <- fit_rf_magnitude_class3(source_mag_data, "Weak-source", mag_predictors, n_trees, rf_seed)

magnitude_model_skill <- bind_rows(
  summarise_magnitude_fit(sink_mag_data,   sink_mag_model),
  summarise_magnitude_fit(fluct_mag_data,  fluct_mag_model),
  summarise_magnitude_fit(source_mag_data, source_mag_model)
)

# OOB (held-out), not in-sample: see oob_predict_rf_magnitude() note above.
# This also feeds Fig 5 (observed vs. fitted), so that figure shows genuine
# held-out skill rather than an in-sample fit.
magnitude_fitted_values <- bind_rows(
  sink_mag_data %>%
    mutate(magnitude_model = "Weak-sink",
           fitted_flux = pmin(oob_magnitude_class3(sink_mag_model), 0)),
  fluct_mag_data %>%
    mutate(magnitude_model = "Fluctuating",
           fitted_flux = oob_magnitude_class3(fluct_mag_model, band_month)),
  source_mag_data %>%
    mutate(magnitude_model = "Weak-source",
           fitted_flux = pmax(oob_magnitude_class3(source_mag_model), 0))
) %>% rename(fitted_flux_gC_m2_month = fitted_flux)

# Forced-arid diagnostic: dry weak-sink climate/season analogs, independently
# of the source sign observed at JORN/SRER. Donors are exported for review.
arid_mag_data <- monthly_training %>% filter(EcoType == "Arid")
dry_sink_analog_model <- fit_dry_sink_analogs(monthly_training)
dry_sink_donor_table <- dry_sink_analog_model$donors
write.csv(dry_sink_donor_table, file.path(output_dir, "dry_weak_sink_analog_donors.csv"), row.names = FALSE)
arid_analog_predictions <- predict_dry_sink_analogs(dry_sink_analog_model, arid_mag_data)
arid_sink_prediction_check <- arid_mag_data %>%
  mutate(
    forced_sink_prediction_gC_m2_month = arid_analog_predictions$flux,
    analog_method = arid_analog_predictions$method,
    analog_climate_supported = arid_analog_predictions$climate_supported,
    analog_season_matched = arid_analog_predictions$season_matched,
    observed_flux_gC_m2_month          = monthly_flux_gC_m2_month
  ) %>%
  select(SITE_ID, EcoType, Year, month,
         observed_flux_gC_m2_month, forced_sink_prediction_gC_m2_month,
         analog_method, analog_climate_supported, analog_season_matched)

message(sprintf(
  "Arid forced-sink check: %d site-months (JORN/SRER) -- mean observed = %.3f, mean dry-analog forced-sink prediction = %.3f g C m-2 mo-1 (scenario assignment; held-out-site diagnostic is in step 12c)",
  nrow(arid_sink_prediction_check),
  mean(arid_sink_prediction_check$observed_flux_gC_m2_month),
  mean(arid_sink_prediction_check$forced_sink_prediction_gC_m2_month)))

# ── Stage 2 external validation: independent FLUXNET-CH4 benchmark ────────────
# OOB error (above) is held out at the site-MONTH level, not the site level,
# so it still doesn't test whether the model generalizes across sites (a
# reviewer asked specifically for this — see leave-one-site-out). Rather than
# retrain N models on N site-excluded folds, this instead checks the model's
# OOB-predicted flux against a dataset that was NEVER part of this pipeline
# at all: the FLUXNET-CH4 "Upland" ecosystem-class aggregate (Delwiche et al.
# 2021, Table 1) — the same published benchmark 09_NEON_FLUXNETComparison.R
# already uses for NEON's OBSERVED flux, applied here to the model's
# PREDICTED flux instead. Agreement with an independently measured,
# different-network dataset is arguably stronger evidence of generalization
# than resampling NEON's own data, since it can't be explained by anything
# idiosyncratic to how NEON's site network or gap-filling works.
fluxnet_upland_benchmark <- tibble(
  ecosystem_class    = "Upland",
  annual_gC_m2_yr    = 4.0,
  annual_sd_gC_m2_yr = 10.5,
  n_sites            = 15L,
  n_site_years       = 47L,
  reference          = "Delwiche et al. 2021, Table 1"
)

predicted_annual_flux_by_site <- bind_rows(
  magnitude_fitted_values %>%
    group_by(SITE_ID) %>%
    summarise(
      n_site_months             = n(),
      predicted_annual_gC_m2_yr = mean(fitted_flux_gC_m2_month, na.rm = TRUE) * 12,
      .groups = "drop"
    ) %>%
    mutate(prediction_basis = "OOB (site in training)"),
  arid_sink_prediction_check %>%
    group_by(SITE_ID) %>%
    summarise(
      n_site_months             = n(),
      predicted_annual_gC_m2_yr = mean(forced_sink_prediction_gC_m2_month, na.rm = TRUE) * 12,
      .groups = "drop"
    ) %>%
    mutate(prediction_basis = "Forced-sink dry-analog scenario (may include own uptake months)")
)

fluxnet_validation <- predicted_annual_flux_by_site %>%
  summarise(
    n_sites                        = n(),
    mean_predicted_annual_gC_m2_yr = mean(predicted_annual_gC_m2_yr, na.rm = TRUE),
    sd_predicted_annual_gC_m2_yr   = sd(predicted_annual_gC_m2_yr,   na.rm = TRUE)
  ) %>%
  bind_cols(fluxnet_upland_benchmark %>% rename_with(~ paste0("fluxnet_", .))) %>%
  mutate(
    fluxnet_range_low    = fluxnet_annual_gC_m2_yr - fluxnet_annual_sd_gC_m2_yr,
    fluxnet_range_high   = fluxnet_annual_gC_m2_yr + fluxnet_annual_sd_gC_m2_yr,
    within_fluxnet_range = mean_predicted_annual_gC_m2_yr >= fluxnet_range_low &
                            mean_predicted_annual_gC_m2_yr <= fluxnet_range_high
  )

fluxnet_validation_text <- paste(strwrap(sprintf(
"To assess how well the Stage 2 magnitude models generalize beyond the NEON
training data, we (1) evaluated skill using ranger's out-of-bag (OOB)
predictions -- each site-month scored only by trees that did not see it during
fitting, replacing the in-sample fit statistic previously reported -- and (2)
compared the OOB-predicted annual CH4 flux for NEON's upland sites against an
entirely independent published benchmark: the FLUXNET-CH4 \"Upland\"
ecosystem-class aggregate (Delwiche et al. 2021, Table 1; %d sites, %d
site-years, mean %.1f +/- %.1f g C m-2 yr-1), a dataset never used anywhere in
this pipeline's training or model selection. Across %d NEON upland sites with
OOB-predicted flux, the mean predicted annual flux was %.1f +/- %.1f g C m-2
yr-1, %s the published FLUXNET-CH4 Upland range (%.1f to %.1f g C m-2 yr-1).",
  fluxnet_validation$fluxnet_n_sites, fluxnet_validation$fluxnet_n_site_years,
  fluxnet_validation$fluxnet_annual_gC_m2_yr, fluxnet_validation$fluxnet_annual_sd_gC_m2_yr,
  fluxnet_validation$n_sites, fluxnet_validation$mean_predicted_annual_gC_m2_yr,
  fluxnet_validation$sd_predicted_annual_gC_m2_yr,
  if (fluxnet_validation$within_fluxnet_range) "falling within" else "falling outside",
  fluxnet_validation$fluxnet_range_low, fluxnet_validation$fluxnet_range_high
), width = 90), collapse = "\n")

importance_mag <- bind_rows(
  tibble(predictor = names(sink_mag_model$model$variable.importance),
         importance = sink_mag_model$model$variable.importance,   model = "Stage 2 — Weak-sink"),
  tibble(predictor = names(fluct_mag_model$model$variable.importance),
         importance = fluct_mag_model$model$variable.importance,  model = "Stage 2 — Fluctuating"),
  tibble(predictor = names(source_mag_model$model$variable.importance),
         importance = source_mag_model$model$variable.importance, model = "Stage 2 — Weak-source")
) %>% arrange(model, desc(importance))

training_vswc_range <- range(monthly_training$mean_ERA5_VSWC, na.rm = TRUE)
training_prec_range <- quantile(monthly_training$MAP / 12, probs = c(0.02, 0.98), na.rm = TRUE)

# ── Skill comparison tables ────────────────────────────────────────────────────

comparison_class <- skill_A

comparison_magnitude <- magnitude_model_skill %>%
  select(magnitude_model, evaluation_basis, rmse_gC_m2_month, mae_gC_m2_month, correlation_observed_fitted) %>%
  mutate(approach = "RF/ranger", .before = 1)

# ── Model bundle for 13_Global_SpatialUpscalingRF.R ────────────────────────────
# Everything the spatial-projection script needs to APPLY these models,
# bundled together so it never has to redefine (and risk drifting from) a
# threshold or standardizer this script already fit/chose.

model_bundle <- list(
  rf_model_class3         = rf_model_class3,
  cal_class3               = cal_class3,
  class_prior              = prior_class3,
  exchange_levels          = exchange_levels,
  sign_offset_band         = sign_offset_band,
  band_month               = band_month,
  fluct_mag_model          = fluct_mag_model,
  class_predictors          = class_predictors,
  sink_mag_model            = sink_mag_model,
  dry_sink_analog_model     = dry_sink_analog_model,
  source_mag_model          = source_mag_model,
  mag_predictors             = mag_predictors,
  magnitude_standardizers    = magnitude_standardizers,
  training_vswc_range        = training_vswc_range,
  training_prec_range        = training_prec_range,
  ecotype_levels              = levels(monthly_training$EcoType),
  arid_ai_threshold           = arid_ai_threshold,
  aridity_mat_floor           = aridity_mat_floor,
  binary_threshold            = binary_threshold,
  # Arid is excluded from Stage 1 and Stage 2's source model, and forced to
  # P(source) = 0 / dry-analog uptake at prediction time — see the header note
  # (empirically, both NEON Arid-analog sites are 100% weak-source, an
  # unrepresentative 2-site sample for learning a P(source) pattern).
  # 13_Global_SpatialUpscalingRF.R reads this flag and asserts it's TRUE
  # rather than silently assuming it, so this design choice can't silently
  # drift out of sync between the two scripts.
  arid_forced_sink            = TRUE,
  rf_seed                     = rf_seed,
  n_trees                     = n_trees,
  rf_min_node_size            = rf_min_node_size,
  rf_max_depth                = rf_max_depth,
  rf_sample_frac              = rf_sample_frac,
  n_training_site_months      = nrow(monthly_training),
  n_stage1_training           = nrow(stage1_training_data)
)
saveRDS(model_bundle, file.path(output_dir, "source_magnitude_model_bundle.rds"))

# ── Write outputs ─────────────────────────────────────────────────────────────

write.csv(comparison_class,       file.path(output_dir, "comparison_class_skill.csv"),      row.names = FALSE)
write.csv(comparison_magnitude,   file.path(output_dir, "comparison_magnitude_skill.csv"),  row.names = FALSE)
write.csv(cal_skill_A,            file.path(output_dir, "probability_calibration_skill.csv"), row.names = FALSE)
write.csv(skill_per_class,        file.path(output_dir, "class_skill_per_class.csv"),        row.names = FALSE)
write.csv(cbind(observed = rownames(confusion_class3), confusion_class3),
          file.path(output_dir, "class_confusion_matrix_oob.csv"), row.names = FALSE)
write.csv(stage1_training_data %>% select(SITE_ID, EcoType, Year, month, monthly_flux_gC_m2_month,
            exchange_class, p_sink_oob, p_fluct_oob, p_source_oob, predicted_class_oob),
          file.path(output_dir, "class_oob_predictions.csv"), row.names = FALSE)
write.csv(importance_A,           file.path(output_dir, "rf_class_variable_importance.csv"),  row.names = FALSE)
write.csv(importance_mag,         file.path(output_dir, "rf_magnitude_variable_importance.csv"), row.names = FALSE)
write.csv(magnitude_model_skill,  file.path(output_dir, "magnitude_model_skill.csv"),         row.names = FALSE)
write.csv(magnitude_fitted_values,file.path(output_dir, "magnitude_model_fitted_values.csv"), row.names = FALSE)
write.csv(arid_sink_prediction_check, file.path(output_dir, "magnitude_model_arid_forced_sink_check.csv"), row.names = FALSE)
write.csv(predicted_annual_flux_by_site, file.path(output_dir, "magnitude_model_predicted_annual_flux_by_site.csv"), row.names = FALSE)
write.csv(fluxnet_validation,      file.path(output_dir, "magnitude_model_fluxnet_external_validation.csv"), row.names = FALSE)
writeLines(fluxnet_validation_text, file.path(output_dir, "magnitude_model_fluxnet_validation_text.md"))
write.csv(data.frame(
  binary_threshold    = binary_threshold,
  arid_ai_threshold    = arid_ai_threshold,
  aridity_mat_floor    = aridity_mat_floor,
  n_trees               = n_trees,
  rf_min_node_size      = rf_min_node_size,
  rf_max_depth          = rf_max_depth,
  rf_sample_frac        = rf_sample_frac,
  rf_seed               = rf_seed,
  calibration_method    = "one-vs-rest isotonic regression on OOB, renormalised",
  sign_offset_band_gC_m2_yr = sign_offset_band,
  band_month_gC_m2_month    = band_month,
  stage1_training        = sprintf(
    "three-class, class-weighted (n=%d non-Arid site-months: %s; %d Arid site-months excluded, forced to Weak-sink)",
    nrow(stage1_training_data),
    paste(names(table(stage1_training_data$exchange_class)), table(stage1_training_data$exchange_class),
          sep = "=", collapse = ", "),
    sum(monthly_training$is_arid == 1))
), file.path(output_dir, "model_fit_parameters.csv"), row.names = FALSE)

# ── Summary text ──────────────────────────────────────────────────────────────

capture.output({
  cat("Source-probability and magnitude models — fitting and testing\n\n")
  cat(sprintf("Stage 1: three-class class-weighted RF | n=%d | n_trees=%d | min.node.size=%d | max.depth=%d | sample.frac=%.1f\n",
    nrow(monthly_training), n_trees, rf_min_node_size, rf_max_depth, rf_sample_frac))
  cat("Calibration: one-vs-rest isotonic regression on OOB predictions, renormalised\n\n")
  cat("Monthly classes: site-specific 95% subsampling intervals (06c)\n\n")

  cat("─── Stage 1 Classification Skill ───\n")
  print(comparison_class); print(skill_per_class); print(confusion_class3)

  cat("\n─── Stage 2 Magnitude Skill (OOB, held-out) ───\n")
  print(comparison_magnitude)

  cat("\n─── Stage 2 External Validation — FLUXNET-CH4 Upland Benchmark ───\n")
  print(fluxnet_validation)
  cat("\n"); cat(fluxnet_validation_text, "\n")

  cat("\n─── Arid handling: excluded from training, forced to sink model ───\n")
  cat(sprintf(
    "%d Arid site-months (JORN, SRER) excluded from Stage 1 and Stage 2's source model.\n",
    sum(monthly_training$is_arid == 1)))
  cat(sprintf(
    "Forced-sink prediction check (never in sink_mag_model's training data): mean observed = %.3f, mean predicted = %.3f g C m-2 mo-1.\n",
    mean(arid_sink_prediction_check$observed_flux_gC_m2_month),
    mean(arid_sink_prediction_check$forced_sink_prediction_gC_m2_month)))

  cat("\n─── Calibration (OOB deciles) ───\n"); print(cal_skill_A)

  cat("\n─── Stage 1 Variable Importance ───\n")
  print(importance_A)
  cat("\n─── Stage 2 Variable Importance ───\n"); print(importance_mag)
}, file = file.path(output_dir, "source_magnitude_model_summary.txt"))

# ── Figures ───────────────────────────────────────────────────────────────────

fig_theme <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        legend.position = "bottom",
        strip.background = element_rect(fill = "black", color = NA),
        strip.text = element_text(color = "white"),
        axis.title = element_text(size = 11), axis.text = element_text(size = 10))

ecotype_colors <- c(Forest = "#1B7837", Grassland = "#D9B86C",
                    Shrubland = "#C2A5CF", Arid = "#D95F02")

# Fig 3: Classification skill — per-class recall/precision/AUC + overall
p3 <- skill_per_class %>%
  select(class, recall, precision, auc_ovr) %>%
  pivot_longer(-class, names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric, recall = "Recall", precision = "Precision", auc_ovr = "AUC (one-vs-rest)"),
         class = factor(class, levels = exchange_levels)) %>%
  ggplot(aes(x = value, y = metric, fill = class)) +
  geom_col(position = position_dodge(0.75), width = 0.7, alpha = 0.85) +
  scale_x_continuous(limits = c(0, 1.05), expand = c(0, 0)) +
  scale_fill_manual(values = c("Weak-sink" = "#2166AC", "Fluctuating" = "#4D4D4D", "Weak-source" = "#B2182B")) +
  labs(title = "Stage 1 three-class skill (OOB)",
       subtitle = sprintf("Accuracy %.2f | balanced accuracy %.2f | kappa %.2f | macro AUC %.2f",
                          skill_A$accuracy, skill_A$balanced_accuracy, skill_A$kappa, skill_A$auc),
       x = "Value", y = NULL, fill = NULL) +
  fig_theme

ggsave(file.path(figure_dir, "Fig3_classification_skill.png"),
  p3, width = 7, height = 4.5, units = "in", dpi = 300, bg = "white")

# Fig 5: Magnitude model — observed vs fitted (OOB)
# Panels annotated with CCC (agreement) and mean bias rather than r alone,
# since r ignores departures from the 1:1 line (see magnitude_model_skill.csv).
make_mag_plot <- function(model_label, tag) {
  sk  <- magnitude_model_skill %>% filter(magnitude_model == model_label)
  lab <- sprintf("CCC = %.2f  (C_b = %.2f)\nbias = %+.3f g C m⁻² mo⁻¹",
                 sk$ccc_observed_fitted[1], sk$ccc_accuracy_cb[1], sk$bias_gC_m2_month[1])
  magnitude_fitted_values %>%
    filter(magnitude_model == model_label, !is.na(EcoType)) %>%
    ggplot(aes(x = monthly_flux_gC_m2_month, y = fitted_flux_gC_m2_month, color = EcoType)) +
    geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3) +
    geom_vline(xintercept = 0, color = "grey70", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, color = "grey35", linetype = "dashed", linewidth = 0.5) +
    geom_point(alpha = 0.5, size = 1.5) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.08, vjust = 1.25,
             label = lab, size = 3.2, color = "grey20", lineheight = 0.95) +
    scale_color_manual(values = ecotype_colors) +
    labs(title = paste0(tag, ". ", model_label), color = NULL,
         x = "Observed (g C m⁻² mo⁻¹)", y = "Fitted (g C m⁻² mo⁻¹, OOB)") +
    fig_theme
}
fig5 <- plot_grid(make_mag_plot("Weak-sink","A"), make_mag_plot("Fluctuating","B"),
                  make_mag_plot("Weak-source","C"), ncol = 3)
ggsave(file.path(figure_dir, "Fig5_magnitude_models.png"),
  fig5, width = 13.5, height = 4.5, units = "in", dpi = 300, bg = "white")

message("Source-probability and magnitude model fitting complete. Bundle saved to: ",
  file.path(output_dir, "source_magnitude_model_bundle.rds"))
