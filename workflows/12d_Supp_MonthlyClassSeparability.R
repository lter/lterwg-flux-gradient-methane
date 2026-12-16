# 12d_Supp_MonthlyClassSeparability.R
# ─────────────────────────────────────────────────────────────────────────────
# How well can a month be assigned to Weak-sink, Fluctuating or Weak-source?
# Supports the three-class Stage 1 used for upscaling (step 12).
#
# Monthly class rule (same everywhere): the 95% day-block bootstrap interval of
# the monthly flux lies above zero -> Weak-source, below -> Weak-sink,
# otherwise Fluctuating (a real near-zero/mixed exchange state). For NEON the
# intervals come from each site's own subsampling (06c); no validation band.
#
#   A. Validation towers: class from EC vs class from GF (same rule, same
#      paired half-hours) — confusion matrix, agreement, Cohen's kappa by site.
#   B. Sparse sampling: GF class from k random half-hours per month vs the
#      full-month EC class.
#   C. NEON upland months: class shares by ecosystem type and season; interval
#      width vs observed coverage.
#   E. Stage 1 three-class skill, OOB (step 12) and leave-one-site-out (12c).
# ─────────────────────────────────────────────────────────────────────────────

library(tidyverse)
library(data.table)
library(patchwork)
source(file.path(if (exists("DirRepo.ch4")) DirRepo.ch4 else ".", "functions/stage1_three_class.R"))

source(file.path(if (exists("DirRepo.ch4")) DirRepo.ch4 else ".", "functions/load_validation_pairs.R"))

root   <- Sys.getenv("LOCALDIR_FLUXGRADIENT", "/Volumes/MaloneLab/Research/FluxGradient")
localdir.ch4 <- Sys.getenv("LOCALDIR_CH4", file.path(root, "METHANE"))
rf_dir <- Sys.getenv("MONTHLY_RF_DIR", file.path(root, "METHANE/Upscaling_Monthly_RF"))
out_dir <- file.path(rf_dir, "OUTPUT"); fig_dir <- file.path(localdir.ch4, "FIGURES")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
validation_input <- load_validation_pairs(root)
write.csv(validation_input$provenance, file.path(out_dir, "monthly_class_validation_input.csv"), row.names = FALSE)
set.seed(12)
B <- 300
class_cols <- c("Weak-sink" = "#2166AC", "Fluctuating" = "#4D4D4D", "Weak-source" = "#B2182B")
kappa3 <- function(a, b) {
  a <- factor(a, exchange_levels); b <- factor(b, exchange_levels)
  po <- mean(a == b); pe <- sum(sapply(exchange_levels, function(k) mean(a == k) * mean(b == k)))
  if (pe >= 1) NA_real_ else (po - pe) / (1 - pe)
}
# Class from a 95% bootstrap interval of the mean, resampling blocks (days)
boot_class <- function(x, block) {
  g <- split(x, block); S <- vapply(g, sum, 0); n <- lengths(g)
  if (length(g) < 3) return(NA_character_)
  bs <- vapply(seq_len(B), function(i) { j <- sample.int(length(g), replace = TRUE); sum(S[j]) / sum(n[j]) }, 0)
  q <- quantile(bs, c(0.025, 0.975))
  if (q[1] > 0) "Weak-source" else if (q[2] < 0) "Weak-sink" else "Fluctuating"
}

# ── A/B. Validation towers ───────────────────────────────────────────────────
val <- validation_input$data %>% filter(is.finite(CH4_FG_mgC_30min), is.finite(CH4_EC_mgC_30min)) %>%
  mutate(day = Year * 1000 + doy)
vm_adopt <- val %>% group_by(SITE_ID, Year, month) %>% filter(n() >= 10) %>%
  summarise(n = n(), EC_class = boot_class(CH4_EC_mgC_30min, day),
            GF_class = boot_class(CH4_FG_mgC_30min, day), .groups = "drop") %>%
  filter(!is.na(EC_class), !is.na(GF_class)) %>%
  mutate(across(c(EC_class, GF_class), ~ factor(.x, exchange_levels)))
val_confusion <- as.data.frame.matrix(table(EC = vm_adopt$EC_class, GF = vm_adopt$GF_class))
sumfun <- function(d) summarise(d, n_months = n(), agreement = mean(EC_class == GF_class),
  kappa = kappa3(EC_class, GF_class), EC_sink = sum(EC_class == "Weak-sink"),
  EC_fluct = sum(EC_class == "Fluctuating"), EC_source = sum(EC_class == "Weak-source"),
  GF_false_sink = sum(GF_class == "Weak-sink" & EC_class != "Weak-sink"))
val_by_site <- bind_rows(vm_adopt %>% group_by(SITE_ID) %>% sumfun() %>% ungroup(),
                         vm_adopt %>% sumfun() %>% mutate(SITE_ID = "All"))

val_full <- val %>% group_by(SITE_ID, Year, month) %>% filter(n() >= 100) %>% ungroup()
ref_ec <- val_full %>% group_by(SITE_ID, Year, month) %>%
  summarise(EC_class = boot_class(CH4_EC_mgC_30min, day), .groups = "drop")
subsample <- map_dfr(c(5, 10, 25, 50, 100), function(k) {
  map_dfr(1:10, function(r) {
    val_full %>% group_by(SITE_ID, Year, month) %>% slice_sample(n = k) %>%
      summarise(GF_class = boot_class(CH4_FG_mgC_30min, seq_along(CH4_FG_mgC_30min)), .groups = "drop") %>%
      left_join(ref_ec, by = c("SITE_ID", "Year", "month")) %>%
      summarise(k = k, rep = r, agreement = mean(GF_class == EC_class, na.rm = TRUE),
                false_sink = mean(GF_class == "Weak-sink" & EC_class != "Weak-sink", na.rm = TRUE))
  })
}) %>% group_by(k) %>%
  summarise(agreement_mean = mean(agreement), agreement_lo = quantile(agreement, 0.05),
            agreement_hi = quantile(agreement, 0.95), false_sink_rate = mean(false_sink), .groups = "drop")

# ── C. NEON upland months (06c intervals) ────────────────────────────────────
nm <- read.csv(file.path(localdir.ch4, "OUTPUT/NEON_site_month_uncertainty.csv")) %>%
  filter(!EcoType %in% c("Wetland", "Cropland")) %>%
  mutate(gapfilled_class = factor(exchange_class, exchange_levels),
         interval_width_gC = upr_gC - lwr_gC,
         obs_bin = cut(n_obs, c(-Inf, 0, 9, 47, 143, Inf), labels = c("0", "1-9", "10-47", "48-143", ">=144")))
neon_shares <- bind_rows(
  nm %>% count(group = "All upland", gapfilled_class),
  nm %>% count(group = EcoType, gapfilled_class),
  nm %>% count(group = paste("Season:", season), gapfilled_class)) %>%
  group_by(group) %>% mutate(share = n / sum(n)) %>% ungroup()
obs_vs_gf <- nm %>% group_by(obs_bin) %>%
  summarise(n_months = n(), median_interval_width_gC = median(interval_width_gC),
            share_fluct = mean(gapfilled_class == "Fluctuating"),
            share_sink = mean(gapfilled_class == "Weak-sink"),
            share_source = mean(gapfilled_class == "Weak-source"), .groups = "drop")
coverage <- nm %>% summarise(n_months = n(), median_obs_fraction = median(f_obs), months_no_obs = sum(n_obs == 0))
band_sens <- tibble()   # no fixed band: intervals are site-specific (06c)

# ── E. Stage 1 skill (from 12 / 12c) ─────────────────────────────────────────
rd <- function(f) { f <- file.path(out_dir, f); if (file.exists(f)) read.csv(f) else NULL }
stage1 <- bind_rows(rd("comparison_class_skill.csv"), rd("class_loso_skill_overall.csv"))
stage1_pc <- bind_rows(rd("class_skill_per_class.csv"), rd("class_loso_skill_per_class.csv"))

write.csv(cbind(EC = rownames(val_confusion), val_confusion), file.path(out_dir, "monthly_class_validation_confusion.csv"), row.names = FALSE)
write.csv(val_by_site, file.path(out_dir, "monthly_class_validation_by_site.csv"), row.names = FALSE)
write.csv(subsample,   file.path(out_dir, "monthly_class_validation_subsampling.csv"), row.names = FALSE)
write.csv(neon_shares, file.path(out_dir, "monthly_class_neon_shares.csv"), row.names = FALSE)
write.csv(obs_vs_gf,   file.path(out_dir, "monthly_class_neon_by_coverage.csv"), row.names = FALSE)

# ── Figure ───────────────────────────────────────────────────────────────────
th <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"), legend.position = "bottom")
cm_long <- vm_adopt %>% count(EC_class, GF_class, .drop = FALSE) %>%
  complete(EC_class = factor(exchange_levels, exchange_levels), GF_class = factor(exchange_levels, exchange_levels), fill = list(n = 0))
all_row <- val_by_site %>% filter(SITE_ID == "All")
pA <- ggplot(cm_long, aes(GF_class, EC_class, fill = n)) + geom_tile(color = "white") +
  geom_text(aes(label = n), size = 4) + scale_fill_gradient(low = "white", high = "#009688") +
  labs(title = "A. Validation towers: monthly class",
       subtitle = sprintf("Agreement %.0f%%, kappa = %.2f (n = %d months)", 100 * all_row$agreement, all_row$kappa, all_row$n_months),
       x = "Gradient (GF) class", y = "Eddy covariance (EC) class", fill = "Months") + th
pB <- ggplot(subsample, aes(k, agreement_mean)) +
  geom_ribbon(aes(ymin = agreement_lo, ymax = agreement_hi), fill = "#009688", alpha = 0.2) +
  geom_line(color = "#009688", linewidth = 1) + geom_point(color = "#009688") +
  geom_line(aes(y = false_sink_rate), color = "#2166AC", linetype = "dashed") +
  scale_x_log10(breaks = c(5, 10, 25, 50, 100)) + scale_y_continuous(limits = c(0, 1)) +
  labs(title = "B. Sparse sampling", subtitle = "GF from k half-hours vs full-month EC (dashed: false-sink rate)",
       x = "Half-hours sampled per month (k)", y = "Class agreement") + th
pC <- neon_shares %>% filter(!grepl("Season", group)) %>%
  ggplot(aes(group, share, fill = gapfilled_class)) + geom_col(width = 0.7) +
  scale_fill_manual(values = class_cols, name = NULL) + coord_flip() +
  labs(title = "C. NEON upland months by class", x = NULL, y = "Share of site-months") + th
pD <- stage1_pc %>% filter(!is.na(recall)) %>%
  mutate(class = factor(class, exchange_levels),
         basis = if_else(grepl("Leave", evaluation_basis), "LOSO (unseen site)", "OOB")) %>%
  ggplot(aes(class, recall, fill = class, alpha = basis)) +
  geom_col(position = position_dodge(0.8), width = 0.75) +
  scale_fill_manual(values = class_cols, guide = "none") + scale_alpha_manual(values = c(0.55, 1), name = NULL) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = "D. Stage 1 recall by class", x = NULL, y = "Recall") + th
fig <- (pA | pB) / (pC | pD) +
  plot_annotation(caption = "Class: 95% bootstrap interval of the monthly flux above zero (Weak-source), below zero (Weak-sink), otherwise Fluctuating. NEON intervals from each site's own subsampling (06c).")
ggsave(file.path(fig_dir, "FigS_MonthlyClassSeparability.png"), fig, width = 12, height = 10, dpi = 300, bg = "white")

# ── Supplement text ──────────────────────────────────────────────────────────
pct <- function(x) sprintf("%.0f%%", 100 * x)
sh <- neon_shares %>% filter(group == "All upland")
s1 <- stage1 %>% mutate(basis = if_else(grepl("Leave", evaluation_basis), "LOSO", "OOB"))
s1t <- if (nrow(s1)) paste(sprintf("%s: accuracy %.2f, balanced accuracy %.2f, kappa %.2f, macro AUC %.2f",
                                   s1$basis, s1$accuracy, s1$balanced_accuracy, s1$kappa, s1$auc), collapse = "; ") else "not available"
txt <- sprintf(
"### Supplementary Note: Distinguishing weak-sink, fluctuating and weak-source months

Each month was classed as weak-source or weak-sink when the 95%% interval of its monthly flux lay entirely above or below zero, and as fluctuating otherwise. Fluctuating months are a real exchange state in which net exchange is near zero or changes sign within the month. For NEON sites the interval combines a day-block bootstrap of the site-month's observed half-hours with a month-block bootstrap of the site's own gap-fill residuals (site-specific; no external uncertainty band).

At the validation towers, applying the same rule to GF and EC fluxes gave the same class in %s of %d months (Cohen's kappa = %.2f; by site: %s). EC recorded %d weak-sink months; GF assigned %d month(s) to weak-sink where EC did not. Drawing only k random GF half-hours per month (k = 5 to 100) reproduced the full-month EC class in %s to %s of months.

Across %d NEON upland site-months (median observed fraction %.1f%%; %d months without observations), %s were weak-source, %s fluctuating and %s weak-sink. Interval width decreases as observed coverage increases (monthly_class_neon_by_coverage.csv). Gap-filling adjusts for the condition-dependent timing of observations, so a month's class reflects the gap-filled budget and its uncertainty rather than the observed half-hours alone.

The three-class Stage 1 model distinguished these states with %s.",
  pct(all_row$agreement), all_row$n_months, all_row$kappa,
  paste(sprintf("%s %s", val_by_site$SITE_ID[val_by_site$SITE_ID != "All"], pct(val_by_site$agreement[val_by_site$SITE_ID != "All"])), collapse = ", "),
  all_row$EC_sink, all_row$GF_false_sink, pct(min(subsample$agreement_mean)), pct(max(subsample$agreement_mean)),
  coverage$n_months, 100 * coverage$median_obs_fraction, coverage$months_no_obs,
  pct(sh$share[sh$gapfilled_class == "Weak-source"]), pct(sh$share[sh$gapfilled_class == "Fluctuating"]),
  pct(sh$share[sh$gapfilled_class == "Weak-sink"]), s1t)
writeLines(txt, file.path(out_dir, "monthly_class_supplement_text.md"))
cat(txt, "\n")
print(val_by_site); print(subsample); print(obs_vs_gf)
