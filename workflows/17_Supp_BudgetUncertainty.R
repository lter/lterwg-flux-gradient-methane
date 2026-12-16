# 17_Supp_BudgetUncertainty.R
# ─────────────────────────────────────────────────────────────────────────────
# Sensitivity of NEON site classes and the upscaled CH4 budget to flux-gradient
# (FG) method bias, estimated against eddy covariance (EC) at the CH4
# validation sites (SE-Sto, SE-Svb, US-Uaf; v3b fluxes).
#
# FG bias is split into two parts (FG = a + b * EC):
#   b  multiplicative (magnitude) bias: pooled OLS slope of monthly mean FG on
#      monthly mean EC (months with >= 100 paired half-hours); 95% CI from a
#      site-month bootstrap. A multiplicative bias cannot change flux sign.
#   a  additive offset (g C m-2 yr-1): the only component that can change sign.
#      Tested values: monthly regression intercept, the signed mean of site
#      offsets, the mean |site offset| (a sensitivity scenario), and the largest
#      |site offset|; each applied with both signs.
#
# Corrected flux: EC = (FG - a) / b.
#   * Site classes: count of NEON sites that remain sink / source when the
#     band |mean annual flux| <= |a| is treated as "Fluctuating" (sign not robust).
#   * Upscaled budget: (Tg_FG - a * A_upland * 16/12 * 1e-2) / b, a uniform
#     stress test (A_upland in Mha from the annual class-area output).
#
# Requires:
#   Validation_Sites/OUTPUT/VAL_FG_vs_EC_30min.csv
#   METHANE/OUTPUT/NEON_ERA5_gapfilled_mean_annual_budget.csv   (step 06)
#   METHANE/Upscaling_Monthly_RF/OUTPUT/annual_budget_three_approaches.csv
#   METHANE/Upscaling_Monthly_RF/OUTPUT/annual_dichotomous_exchange_class_area.csv
# Outputs (Upscaling_Monthly_RF/OUTPUT):
#   val_bias_components.csv, val_bias_site_offsets.csv,
#   site_class_offset_sensitivity.csv, budget_uncertainty_scenarios.csv,
#   budget_uncertainty_supplement_text.md
#   FIGURES/FigS_Budget_Uncertainty.png
# ─────────────────────────────────────────────────────────────────────────────

library(tidyverse)
library(patchwork)

source(file.path(if (exists("DirRepo.ch4")) DirRepo.ch4 else ".", "functions/load_validation_pairs.R"))

root      <- Sys.getenv("LOCALDIR_FLUXGRADIENT", "/Volumes/MaloneLab/Research/FluxGradient")
localdir.ch4 <- Sys.getenv("LOCALDIR_CH4", file.path(root, "METHANE"))
rf_dir    <- Sys.getenv("MONTHLY_RF_DIR", file.path(localdir.ch4, "Upscaling_Monthly_RF"))
val_dir   <- Sys.getenv("LOCALDIR_VAL", unset = file.path(root, "Validation_Sites"))
fig_dir   <- file.path(localdir.ch4, "FIGURES")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
rf_output_dir <- file.path(rf_dir, "OUTPUT")
gmb_target    <- -35                 # Tg CH4 yr-1 (GMB upland soil sink reference)
hh_per_year   <- 17520
tg_per_gC_mha <- 0.0133333333333333  # g C m-2 yr-1 x Mha -> Tg CH4 yr-1 (x16/12 x1e-2)
set.seed(17)

# ── 1. Validation bias components ────────────────────────────────────────────
validation_input <- load_validation_pairs(root)
write.csv(validation_input$provenance, file.path(rf_output_dir, "budget_uncertainty_validation_input.csv"), row.names = FALSE)
val <- validation_input$data %>%
  filter(is.finite(CH4_FG_mgC_30min), is.finite(CH4_EC_mgC_30min))

site_offsets <- val %>%
  group_by(SITE_ID) %>%
  summarise(n_pairs = n(),
            mean_EC_mgC_30min = mean(CH4_EC_mgC_30min),
            mean_FG_mgC_30min = mean(CH4_FG_mgC_30min),
            offset_gC_m2_yr   = mean(CH4_FG_mgC_30min - CH4_EC_mgC_30min) * hh_per_year / 1000,
            .groups = "drop")

monthly <- val %>%
  group_by(SITE_ID, Year, month) %>%
  summarise(FG = mean(CH4_FG_mgC_30min), EC = mean(CH4_EC_mgC_30min), n = n(), .groups = "drop") %>%
  filter(n >= 100)
fit_ab <- function(d) { f <- lm(FG ~ EC, data = d); c(a = unname(coef(f)[1]), b = unname(coef(f)[2])) }
ab   <- fit_ab(monthly)
boot <- map_dfr(1:2000, ~ fit_ab(monthly[sample(nrow(monthly), replace = TRUE), ]) %>% as.list() %>% as_tibble())
r_monthly <- cor(monthly$FG, monthly$EC)

slope_b    <- ab[["b"]]
slope_ci   <- quantile(boot$b, c(0.025, 0.975))
int_a_gC   <- ab[["a"]] * hh_per_year / 1000
int_ci_gC  <- quantile(boot$a, c(0.025, 0.975)) * hh_per_year / 1000
off_signed <- mean(site_offsets$offset_gC_m2_yr)
off_absmean<- mean(abs(site_offsets$offset_gC_m2_yr))
off_max    <- max(abs(site_offsets$offset_gC_m2_yr))

components <- tibble(
  component = c("slope_b", "intercept_a_monthly", "offset_signed_mean_sites",
                "offset_mean_abs_sites", "offset_max_abs_site"),
  value     = c(slope_b, int_a_gC, off_signed, off_absmean, off_max),
  lwr95     = c(slope_ci[[1]], int_ci_gC[[1]], NA, NA, NA),
  upr95     = c(slope_ci[[2]], int_ci_gC[[2]], NA, NA, NA),
  units     = c("FG/EC", rep("g C m-2 yr-1", 4)),
  note      = c(sprintf("pooled monthly OLS, n = %d site-months, r = %.2f", nrow(monthly), r_monthly),
                "pooled monthly OLS intercept", "mean of site mean paired FG-EC",
                "validation-offset sensitivity band; not the production class rule", "largest site |FG-EC|")
)
write.csv(components,   file.path(rf_output_dir, "val_bias_components.csv"), row.names = FALSE)
write.csv(site_offsets, file.path(rf_output_dir, "val_bias_site_offsets.csv"), row.names = FALSE)
print(components)

# ── 2. NEON site-class sensitivity to the offset band ────────────────────────
site_budget <- read.csv(file.path(localdir.ch4, "OUTPUT/NEON_ERA5_gapfilled_mean_annual_budget.csv"))
yearsign <- if ("era5_annual_behavior_yearsign" %in% names(site_budget)) site_budget$era5_annual_behavior_yearsign else
  site_budget$era5_annual_behavior
bands <- tibble(
  band_label = c("None (year sign only)", "Monthly intercept", "Mean |site offset| (sensitivity)", "Largest |site offset|"),
  band_gC    = c(0, abs(int_a_gC), off_absmean, off_max)
)
class_sens <- bands %>%
  mutate(counts = map(band_gC, function(bd) {
    cls <- ifelse(abs(site_budget$mean_era5_gapfilled_annual_budget_gC_m2_yr) <= bd, "Fluctuating", as.character(yearsign))
    tibble(n_sink = sum(cls == "Weak-sink"), n_fluct = sum(cls == "Fluctuating"), n_source = sum(cls == "Weak-source"),
           sinks = paste(sort(site_budget$SITE_ID[cls == "Weak-sink"]), collapse = " "))
  })) %>% unnest(counts)
write.csv(class_sens, file.path(rf_output_dir, "site_class_offset_sensitivity.csv"), row.names = FALSE)
print(class_sens)

# ── 3. Upscaled budget sensitivity ───────────────────────────────────────────
annual_budget <- read.csv(file.path(rf_output_dir, "annual_budget_three_approaches.csv"))
area <- read.csv(file.path(rf_output_dir, "annual_dichotomous_exchange_class_area.csv")) %>%
  group_by(Year) %>% summarise(area_mha = sum(area_mha), .groups = "drop")

budget_long <- annual_budget %>%
  pivot_longer(c(continuous_tg_ch4_yr, balanced_tg_ch4_yr, constrained_tg_ch4_yr),
               names_to = "approach_raw", values_to = "annual_tg_ch4_yr") %>%
  mutate(approach = recode(approach_raw, continuous_tg_ch4_yr = "Continuous",
                           balanced_tg_ch4_yr = "Categorical", constrained_tg_ch4_yr = "All-Sink"),
         approach = factor(approach, levels = c("Continuous", "Categorical", "All-Sink"))) %>%
  left_join(area, by = "Year") %>%
  mutate(area_mha = ifelse(is.na(area_mha), mean(area$area_mha), area_mha))

offsets <- tibble(offset_gC = sort(unique(round(c(0, int_a_gC, off_signed,
                                   -off_absmean, off_absmean, -off_max, off_max), 3))))
slopes  <- tibble(slope_label = c("b = 1", sprintf("b = %.2f", slope_b),
                                  sprintf("b = %.2f (95%% lwr)", slope_ci[[1]]), sprintf("b = %.2f (95%% upr)", slope_ci[[2]])),
                  b = c(1, slope_b, slope_ci[[1]], slope_ci[[2]]))

scen <- crossing(budget_long, offsets, slopes) %>%
  mutate(adj_tg = (annual_tg_ch4_yr - offset_gC * area_mha * tg_per_gC_mha) / b)
scenario_summary <- scen %>%
  group_by(approach, offset_gC, slope_label, b) %>%
  summarise(mean_adj_tg = mean(adj_tg), sd_adj_tg = sd(adj_tg),
            pct_pos_years = mean(adj_tg > 0) * 100, .groups = "drop") %>%
  mutate(gap_to_gmb = mean_adj_tg - gmb_target)
write.csv(scenario_summary, file.path(rf_output_dir, "budget_uncertainty_scenarios.csv"), row.names = FALSE)

tg_per_offset <- mean(area$area_mha) * tg_per_gC_mha
base <- budget_long %>% group_by(approach) %>% summarise(base = mean(annual_tg_ch4_yr), .groups = "drop")
breakeven <- base %>% mutate(offset_to_zero_gC = base / tg_per_offset)
print(breakeven)

# ── 4. Figure ────────────────────────────────────────────────────────────────
base_theme <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
        legend.position = "bottom")
approach_colors <- c(Continuous = "#009688", Categorical = "#9C27B0", `All-Sink` = "#E07B39")

pA <- ggplot(monthly, aes(EC, FG, color = SITE_ID)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(alpha = 0.8) +
  geom_abline(slope = slope_b, intercept = ab[["a"]], color = "black", linewidth = 0.8) +
  labs(title = "A. Validation: monthly FG vs EC",
       subtitle = sprintf("FG = %.3f + %.2f EC  (b 95%% CI %.2f–%.2f; r = %.2f)",
                          ab[["a"]], slope_b, slope_ci[[1]], slope_ci[[2]], r_monthly),
       x = expression("EC CH"[4]*" (mg C m"^-2*" 30 min"^-1*")"),
       y = expression("FG CH"[4]*" (mg C m"^-2*" 30 min"^-1*")"), color = NULL) +
  base_theme

pB <- class_sens %>%
  select(band_label, band_gC, n_sink, n_fluct, n_source) %>%
  pivot_longer(starts_with("n_"), names_to = "class", values_to = "n") %>%
  mutate(class = factor(recode(class, n_sink = "Weak-sink", n_fluct = "Fluctuating", n_source = "Weak-source"),
                        levels = c("Weak-sink", "Fluctuating", "Weak-source")),
         band = factor(sprintf("%s\n±%.2f", band_label, band_gC),
                       levels = unique(sprintf("%s\n±%.2f", class_sens$band_label, class_sens$band_gC)))) %>%
  ggplot(aes(band, n, fill = class)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), color = "white", size = 3.5) +
  scale_fill_manual(values = c("Weak-sink" = "#2166AC", "Fluctuating" = "#4D4D4D", "Weak-source" = "#B2182B"), name = NULL) +
  labs(title = "B. NEON site classes vs offset band",
       x = expression("Offset band (g C m"^-2*" yr"^-1*")"), y = "Number of sites") +
  base_theme + theme(axis.text.x = element_text(size = 8))

pC <- scenario_summary %>%
  filter(slope_label %in% c("b = 1", sprintf("b = %.2f", slope_b))) %>%
  ggplot(aes(offset_gC, mean_adj_tg, color = approach, linetype = slope_label)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = gmb_target - 1, ymax = gmb_target + 1, fill = "#2166AC", alpha = 0.12) +
  geom_hline(yintercept = gmb_target, color = "#2166AC", linetype = "dashed") +
  geom_hline(yintercept = 0, color = "grey40") +
  geom_vline(xintercept = c(-off_absmean, off_absmean), color = "grey60", linetype = "dotted") +
  geom_line(linewidth = 0.9) + geom_point(size = 2) +
  scale_color_manual(values = approach_colors, name = NULL) +
  scale_linetype_manual(values = c("solid", "dashed"), name = NULL) +
  labs(title = "C. Upscaled budget vs additive offset",
       subtitle = sprintf("1 g C m⁻² yr⁻¹ uniform offset = %.0f Tg CH₄ yr⁻¹", tg_per_offset),
       x = expression("Additive offset a removed (g C m"^-2*" yr"^-1*")"),
       y = expression("Mean annual budget (Tg CH"[4]*" yr"^-1*")")) +
  base_theme

fig <- (pA | pB) / pC + plot_layout(heights = c(1, 1)) +
  plot_annotation(caption = paste(
    "Corrected flux = (FG − a) / b. Additive offsets are applied uniformly to every upland cell as a stress test;",
    "validation is based on three source-dominated sites and does not constrain offsets at upland sink sites.", sep = "\n"))
ggsave(file.path(fig_dir, "FigS_Budget_Uncertainty.png"), fig, width = 13, height = 11, dpi = 300, bg = "white")
message("Saved FigS_Budget_Uncertainty.png")

# ── 5. Supplement text ───────────────────────────────────────────────────────
cs  <- function(lbl) class_sens %>% filter(band_label == lbl)
adopted <- cs("Mean |site offset| (sensitivity)"); none <- cs("None (year sign only)"); mx <- cs("Largest |site offset|"); mi <- cs("Monthly intercept")
cont <- function(off, bl) scenario_summary %>% filter(approach == "Continuous", abs(offset_gC - off) < 1e-6, slope_label == bl) %>% pull(mean_adj_tg)
txt <- sprintf(
"### Supplemental Text: Sensitivity of site classes and the upscaled budget to FG method bias

We separated FG method bias into multiplicative and additive components by regressing monthly mean FG on monthly mean EC CH4 flux at the three validation sites (FG = a + b·EC; n = %d site-months with ≥ 100 paired half-hours; r = %.2f). The slope was b = %.2f (95%% bootstrap CI %.2f–%.2f), indicating that FG overestimates flux magnitude by about %.0f%%. A multiplicative bias of this size scales budgets but cannot change the sign of any site or grid cell. The pooled intercept was small (a = %.2f g C m⁻² yr⁻¹; 95%% CI %.2f to %.2f), but mean paired FG−EC offsets differed among sites (%s g C m⁻² yr⁻¹), with no consistent direction (signed mean %+.2f). As a sensitivity scenario, we used the mean absolute site offset (%.2f g C m⁻² yr⁻¹) as the band within which a NEON site's annual sign is not considered robust; such sites are classed as Fluctuating together with sites whose sign varies between years.

Under this sensitivity scenario, %d sites are classed as weak sinks, %d as fluctuating and %d as weak sources (year-sign-only classification: %d / %d / %d). Using the monthly intercept (±%.2f) instead gives %d / %d / %d, and the largest site offset (±%.2f) gives %d / %d / %d. Sites that remain sinks under this sensitivity band: %s.

At the continental scale, a uniform additive offset of 1 g C m⁻² yr⁻¹ over the %.0f Mha upland area corresponds to %.0f Tg CH₄ yr⁻¹. The Continuous budget (%.1f Tg CH₄ yr⁻¹ at baseline; %.1f after slope correction) would reach zero with a uniform offset of %.2f g C m⁻² yr⁻¹. Removing the signed mean validation offset (%+.2f) gives %.1f Tg CH₄ yr⁻¹ (slope-corrected), and ±%.2f gives %.1f to %.1f Tg CH₄ yr⁻¹. The sign of the upscaled budget is therefore not constrained by the available validation data; the validation sites are source-dominated wetlands/forests and do not constrain offsets at upland sink sites. These uniform-offset scenarios are stress tests, not a statistical uncertainty interval. Production exchange classes use site-specific subsampling intervals (step 06c), not this validation-offset band.",
  nrow(monthly), r_monthly, slope_b, slope_ci[[1]], slope_ci[[2]], (slope_b - 1) * 100,
  int_a_gC, int_ci_gC[[1]], int_ci_gC[[2]],
  paste(sprintf("%s %+.2f", site_offsets$SITE_ID, site_offsets$offset_gC_m2_yr), collapse = ", "), off_signed, off_absmean,
  adopted$n_sink, adopted$n_fluct, adopted$n_source, none$n_sink, none$n_fluct, none$n_source,
  mi$band_gC, mi$n_sink, mi$n_fluct, mi$n_source, mx$band_gC, mx$n_sink, mx$n_fluct, mx$n_source, adopted$sinks,
  mean(area$area_mha), tg_per_offset,
  base$base[base$approach == "Continuous"], base$base[base$approach == "Continuous"] / slope_b,
  breakeven$offset_to_zero_gC[breakeven$approach == "Continuous"],
  off_signed, cont(round(off_signed, 3), sprintf("b = %.2f", slope_b)),
  off_absmean, cont(round(off_absmean, 3), sprintf("b = %.2f", slope_b)), cont(round(-off_absmean, 3), sprintf("b = %.2f", slope_b)))
writeLines(txt, file.path(rf_output_dir, "budget_uncertainty_supplement_text.md"))
cat(txt, "\n")
