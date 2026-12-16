# Three-class monthly exchange state (Weak-sink / Fluctuating / Weak-source)
# shared by 12_SourceProp_MagnitudeModels.R, 12c_GeneralizationTest.R,
# 12d_Supp_MonthlyClassSeparability.R and 13_Global_SpatialUpscalingRF.R.
#
# A month is Weak-source (Weak-sink) when the 95% interval of its gap-filled
# monthly budget, from the site's own subsampling uncertainty
# (06c_NEON_SubsampleUncertainty.R), lies above (below) zero, and Fluctuating
# otherwise. Fluctuating is a real exchange state (net exchange near zero /
# mixed sign within the month), not a data-quality flag.

exchange_levels <- c("Weak-sink", "Fluctuating", "Weak-source")

# Annual band (g C m-2 yr-1): CH4_SIGN_OFFSET_BAND overrides; otherwise
# computed from the validation file exactly as in step 06; 1.22 fallback.
get_sign_offset_band <- function(root = Sys.getenv("LOCALDIR_FLUXGRADIENT",
                                   "/Volumes/MaloneLab/Research/FluxGradient")) {
  b <- suppressWarnings(as.numeric(Sys.getenv("CH4_SIGN_OFFSET_BAND", NA)))
  if (is.finite(b)) return(b)
  f <- file.path(Sys.getenv("LOCALDIR_VAL", file.path(root, "Validation_Sites")),
                 "OUTPUT/VAL_FG_vs_EC_30min.csv")
  if (!file.exists(f)) { message("Validation file not found; band = 1.22"); return(1.22) }
  v <- read.csv(f)
  v <- v[is.finite(v$CH4_FG_mgC_30min) & is.finite(v$CH4_EC_mgC_30min), ]
  off <- tapply(v$CH4_FG_mgC_30min - v$CH4_EC_mgC_30min, v$SITE_ID, mean) * 17520 / 1000
  round(mean(abs(off)), 2)
}

# Monthly classes from 06c (site-specific subsampling intervals)
load_month_classes <- function(localdir.ch4) {
  f <- file.path(localdir.ch4, "OUTPUT/NEON_site_month_uncertainty.csv")
  if (!file.exists(f)) stop("Run 06c_NEON_SubsampleUncertainty.R first: ", f)
  read.csv(f) %>%
    dplyr::transmute(SITE_ID = as.character(SITE_ID), Year = as.integer(Year), month = as.integer(month),
                     exchange_class = factor(exchange_class, levels = exchange_levels),
                     month_lwr_gC = lwr_gC, month_upr_gC = upr_gC, month_se_gC = se_gC)
}

classify_month <- function(flux_gC_m2_month, band_month) {
  factor(dplyr::case_when(
    flux_gC_m2_month >  band_month ~ "Weak-source",
    flux_gC_m2_month < -band_month ~ "Weak-sink",
    TRUE                           ~ "Fluctuating"), levels = exchange_levels)
}

# ── Stage 1: three-class probability forest ─────────────────────────────────
# All non-Arid months are used, with inverse-frequency class weights in the
# splitting rule (ranger class.weights) so each class carries equal weight; no
# downsampling. Case weights are NOT used: with sampling without replacement
# they put (almost) every rare-class month in-bag, leaving no OOB predictions
# for Weak-sink months and collapsing their calibrated probability to zero.
fit_rf_class3 <- function(training_data, predictors, n_trees = 500, min_node = 20,
                          max_depth = 8, sample_frac = 0.7, seed = 42) {
  y  <- factor(training_data$exchange_class, levels = exchange_levels)
  tb <- table(y)
  cw <- as.numeric(length(y) / (length(tb) * tb))   # in factor-level order
  ranger::ranger(
    formula = stats::reformulate(predictors, response = "exchange_class"),
    data = dplyr::mutate(training_data, exchange_class = y),
    num.trees = n_trees, probability = TRUE, class.weights = cw,
    min.node.size = min_node, max.depth = max_depth, replace = FALSE,
    sample.fraction = sample_frac, importance = "impurity", seed = seed)
}

prob_matrix <- function(p) {
  p <- as.matrix(p)
  miss <- setdiff(exchange_levels, colnames(p))
  if (length(miss)) p <- cbind(p, matrix(0, nrow(p), length(miss), dimnames = list(NULL, miss)))
  p[, exchange_levels, drop = FALSE]
}

# One-vs-rest isotonic calibration on OOB probabilities, then renormalised.
fit_calibration_class3 <- function(oob_prob, observed) {
  oob_prob <- prob_matrix(oob_prob)
  lapply(setNames(exchange_levels, exchange_levels), function(k) {
    x <- oob_prob[, k]; ok <- is.finite(x); x <- x[ok]
    yk <- as.numeric(observed[ok] == k); o <- order(x)
    list(x = x[o], y = stats::isoreg(x[o], yk[o])$yf)
  })
}

calibrate_class3 <- function(cal, prob) {
  prob <- prob_matrix(prob)
  out <- sapply(exchange_levels, function(k) {
    pmin(pmax(stats::approx(cal[[k]]$x, cal[[k]]$y, xout = prob[, k], method = "linear",
                            rule = 2, ties = "ordered")$y, 0), 1)
  })
  out <- matrix(out, ncol = 3, dimnames = list(NULL, exchange_levels))
  s <- rowSums(out); bad <- !is.finite(s) | s <= 0
  out[!bad, ] <- out[!bad, ] / s[!bad]
  out[bad, ] <- prob[bad, ]
  out
}

predict_class3 <- function(model, cal, newdata) {
  calibrate_class3(cal, predict(model, data = newdata)$predictions)
}

# Calibrated OOB probabilities for the training rows; the rare rows never
# left out of bag (non-finite OOB) fall back to the full-forest prediction.
oob_calibrated_class3 <- function(model, cal, training_data) {
  p <- calibrate_class3(cal, model$predictions)
  bad <- rowSums(is.finite(p)) < 3
  if (any(bad)) p[bad, ] <- predict_class3(model, cal, training_data[bad, , drop = FALSE])
  p
}

# Arid rows: forced Weak-sink (P(sink) = 1), as in the binary design.
force_arid_class3 <- function(prob, is_arid) {
  prob[is_arid == 1, ] <- matrix(c(1, 0, 0), sum(is_arid == 1), 3, byrow = TRUE)
  prob
}

# Class assignment. Calibrated probabilities carry the training base rates
# (Weak-sink months are rare), so a plain argmax almost never assigns
# Weak-sink. With `prior` (training class frequencies) the decision is the
# argmax of P(k)/prior(k), i.e. the balanced (equal-cost-per-class) rule that
# the original 1:1 binary design used. Probabilities themselves are unchanged.
class_prior <- function(observed) {
  tb <- table(factor(observed, levels = exchange_levels)); as.numeric(tb / sum(tb))
}
argmax_class <- function(prob, prior = NULL) {
  prob <- prob_matrix(prob)
  if (!is.null(prior)) prob <- sweep(prob, 2, pmax(prior, 1e-9), "/")
  factor(exchange_levels[max.col(prob, ties.method = "first")], levels = exchange_levels)
}

auc_ovr <- function(observed_bin, score) {
  ok <- is.finite(score); observed_bin <- observed_bin[ok]; score <- score[ok]
  n1 <- sum(observed_bin); n0 <- sum(!observed_bin)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(score); (sum(r[observed_bin]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

skill_class3 <- function(prob, observed, label, basis, prior = NULL) {
  prob <- prob_matrix(prob)
  ok <- rowSums(is.finite(prob)) == 3 & !is.na(observed)
  if (any(!ok)) message(sprintf("skill_class3: %d row(s) with missing probabilities dropped", sum(!ok)))
  prob <- prob[ok, , drop = FALSE]; observed <- observed[ok]
  observed <- factor(observed, levels = exchange_levels); pred <- argmax_class(prob, prior)
  Y <- sapply(exchange_levels, function(k) as.numeric(observed == k))
  po <- mean(pred == observed)
  pe <- sum(sapply(exchange_levels, function(k) mean(pred == k) * mean(observed == k)))
  per <- purrr::map_dfr(exchange_levels, function(k) tibble::tibble(
    class = k, n_observed = sum(observed == k), n_predicted = sum(pred == k),
    recall = mean(pred[observed == k] == k),
    precision = if (any(pred == k)) mean(observed[pred == k] == k) else NA_real_,
    auc_ovr = auc_ovr(observed == k, prob[, k])))
  overall <- tibble::tibble(
    model = label, evaluation_basis = basis, n_site_months = length(observed),
    n_sink_months = sum(observed == "Weak-sink"), n_fluct_months = sum(observed == "Fluctuating"),
    n_source_months = sum(observed == "Weak-source"),
    accuracy = po, balanced_accuracy = mean(per$recall, na.rm = TRUE), kappa = (po - pe) / (1 - pe),
    auc = mean(per$auc_ovr, na.rm = TRUE),
    brier_score = mean(rowSums((prob - Y)^2)),
    brier_null = mean(rowSums((matrix(colMeans(Y), nrow(Y), 3, byrow = TRUE) - Y)^2)))
  overall$brier_skill_score <- 1 - overall$brier_score / overall$brier_null
  list(overall = overall, per_class = dplyr::mutate(per, model = label, evaluation_basis = basis),
       confusion = as.data.frame.matrix(table(observed = observed, predicted = pred)))
}

calibration_table_class3 <- function(prob, observed, nbins = 10) {
  purrr::map_dfr(exchange_levels, function(k) {
    tibble::tibble(p = prob[, k], o = as.numeric(observed == k)) %>%
      dplyr::filter(is.finite(p), is.finite(o)) %>%
      dplyr::mutate(prob_bin = dplyr::ntile(p, nbins)) %>%
      dplyr::group_by(prob_bin) %>%
      dplyr::summarise(n = dplyr::n(), mean_cal_prob = mean(p), observed_fraction = mean(o),
                       .groups = "drop") %>%
      dplyr::mutate(class = k)
  })
}

# ── Stage 2 magnitude models ────────────────────────────────────────────────
# Weak-sink / Weak-source: log |flux| regression (as before).
# Fluctuating: signed flux regression, predictions clamped to the band.
fit_rf_magnitude_class3 <- function(training_data, state_name, predictors,
                                    n_trees = 500, seed = 42) {
  if (state_name == "Fluctuating") {
    return(list(model = ranger::ranger(stats::reformulate(predictors, "monthly_flux_gC_m2_month"),
                                       data = training_data, num.trees = n_trees,
                                       importance = "impurity", seed = seed),
                engine = "ranger_signed", state = state_name))
  }
  training_data <- dplyr::mutate(training_data,
    log_abs_flux = log(pmax(abs(monthly_flux_gC_m2_month), 1e-6)))
  list(model = ranger::ranger(stats::reformulate(predictors, "log_abs_flux"), data = training_data,
                              num.trees = n_trees, importance = "impurity", seed = seed),
       engine = "ranger_log_abs", state = state_name)
}

transform_magnitude <- function(fit, raw, band_month = Inf) {
  switch(fit$state,
    "Weak-sink"   = -exp(raw),
    "Weak-source" =  exp(raw),
    "Fluctuating" = pmin(pmax(raw, -band_month), band_month))
}
predict_magnitude_class3 <- function(fit, newdata, band_month = Inf)
  transform_magnitude(fit, predict(fit$model, data = newdata)$predictions, band_month)
oob_magnitude_class3 <- function(fit, band_month = Inf)
  transform_magnitude(fit, fit$model$predictions, band_month)
