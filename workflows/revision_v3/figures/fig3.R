# Fig. 3 (updated): ecosystem-scale total CH4 flux (71 towers) vs the process-model
# (MeMo v1.0) estimate of the upland soil sink. SMUD chamber records are shown for
# context only (blue-grey) and are not used as a soil-sink estimate.
# Same plotting style as workflows/09_NEON_FLUXNETComparison.R.
# figures/fig3.R: ported from workflows/depreciaded/2026-12-17/workflows/review_stage1/figures_final/scripts/fig3_total.R. Reads OUT/fig3_long_mapfix.csv
# (14_fig3_long_mapfix.py); writes OUT/figures/fig3_total_flux_soilsink_comparison.png. Run: OUT=<out> Rscript fig3.R
suppressMessages({library(ggplot2);library(dplyr);library(patchwork);library(scales)})
OUT <- Sys.getenv("OUT", "revision_v3"); dir.create(file.path(OUT, "figures"), showWarnings = FALSE)
d <- read.csv(file.path(OUT, "fig3_long_mapfix.csv"))
eco_levels <- c("Forest","Shrubland","Grassland/Savanna","Arid","All Upland")
row_levels <- c("Chambers","Process model","GF towers","EC towers")
sink_threshold <- 1; source_threshold <- 5   # class thresholds used in the paper
d_all <- d %>% distinct(rec, source_row, .keep_all = TRUE) %>% mutate(ecosystem_group = "All Upland")
bar <- bind_rows(d, d_all) %>%
  mutate(ecosystem_group = factor(ecosystem_group, levels = eco_levels),
         source_row = factor(source_row, levels = row_levels),
         sign_class = factor(ifelse(flux < 0, "Sink", ifelse(flux > 0, "Source", "Fluctuating")),
                             levels = c("Sink","Fluctuating","Source")))
sign_colors      <- c("Sink" = "#1f4e8c", "Fluctuating" = "grey35", "Source" = "#a6262b")
sign_colors_dark <- c("Sink" = "#0f2a4f", "Fluctuating" = "grey15", "Source" = "#5e1417")
xbreaks <- c(-20, -5, -1, -0.1, 0, 0.1, 1, 5, 10, 100)
zones <- list(
  annotate("rect", xmin = -Inf, xmax = -sink_threshold, ymin = -Inf, ymax = Inf, fill = "#1f4e8c", alpha = 0.22),
  annotate("rect", xmin = -sink_threshold, xmax = 0, ymin = -Inf, ymax = Inf, fill = "#5b9bd5", alpha = 0.18),
  annotate("rect", xmin = 0, xmax = source_threshold, ymin = -Inf, ymax = Inf, fill = "#e8846b", alpha = 0.18),
  annotate("rect", xmin = source_threshold, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#a6262b", alpha = 0.18),
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.5),
  geom_vline(xintercept = c(-sink_threshold, source_threshold), linetype = "dotted", color = "grey45", linewidth = 0.4))
xscale <- scale_x_continuous(trans = pseudo_log_trans(sigma = 0.01), breaks = xbreaks, labels = as.character(xbreaks))
xbA <- c(-10, -1, -0.1, 0, 0.1, 1, 10, 100)
xscaleA <- scale_x_continuous(trans = pseudo_log_trans(sigma = 0.01), breaks = xbA, labels = as.character(xbA))
xlab <- expression("CH"[4] * " flux (mg C m"^-2 * " d"^-1 * ")")
n_lab <- bar %>% count(ecosystem_group, source_row)
comparison_figure <- ggplot() + zones +
  geom_boxplot(data = bar, aes(x = flux, y = source_row, fill = sign_class, color = sign_class),
               orientation = "y", width = 0.6, linewidth = 0.4, alpha = 0.85,
               outlier.size = 1.2, outlier.alpha = 0.6, position = position_identity()) +
  geom_text(data = n_lab, aes(x = -Inf, y = source_row, label = paste0("n = ", n)),
            hjust = -0.1, vjust = -1.15, size = 2.6, color = "#1f1f1e") +
  facet_wrap(~ ecosystem_group, ncol = 3, drop = FALSE) +
  scale_fill_manual(values = sign_colors, breaks = c("Sink","Source"), name = "Flux direction") +
  scale_color_manual(values = sign_colors_dark, breaks = c("Sink","Source"), guide = "none") +
  xscaleA + scale_y_discrete(limits = rev(row_levels), drop = FALSE) +
  labs(x = xlab, y = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", legend.justification = "center",
        plot.margin = margin(t = 2, r = 6, b = 2, l = 2),
        axis.title = element_text(size = 9), axis.text = element_text(size = 8, color = "#1f1f1e"),
        axis.text.y = element_text(size = 8.5, color = rev(c("#5b6f82","#8c6d46","#1f1f1e","#1f1f1e")), face = rev(c("plain","bold","plain","plain"))),
        plot.title = element_text(face = "bold", size = 9.5), legend.text = element_text(size = 8.5), legend.title = element_text(size = 8.5),
        strip.background = element_rect(fill = "black", color = NA),
        strip.text = element_text(face = "bold", size = 9, color = "white"),
        panel.spacing = unit(0.6, "lines"), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
# B: towers vs chambers, all uplands
dens <- d %>% distinct(rec, source_row, .keep_all = TRUE) %>%
  filter(source_row != "Process model") %>%
  mutate(group = ifelse(source_row == "Chambers", "Chambers", "Towers"))
dens$group <- factor(dens$group, levels = c("Towers","Chambers"))
cols <- c("Towers" = "#3a3a38", "Chambers" = "#5b6f82")
nl <- dens %>% count(group) %>% mutate(label = paste0(group, "\n(n = ", n, ")"))
rng <- range(dens$flux); pslog <- pseudo_log_trans(sigma = 0.01)
zm <- function(lo, hi) pslog$inverse(mean(pslog$transform(c(lo, hi))))
zx <- c(zm(rng[1], -sink_threshold), zm(-sink_threshold, 0), zm(0, source_threshold), zm(source_threshold, rng[2]))
flux_density_figure <- ggplot(dens, aes(x = flux, fill = group, color = group)) + zones +
  annotate("text", x = zx, y = Inf, label = c("Strong-sink","Weak-sink","Weak-source","Strong-source"),
           vjust = 1.3, size = 2.8, fontface = "bold", color = "#1f1f1e") +
  geom_density(alpha = 0.35, linewidth = 1.0, trim = FALSE) + xscale +

  scale_fill_manual(values = cols, labels = setNames(nl$label, nl$group), name = "Data source") +
  scale_color_manual(values = cols, labels = setNames(nl$label, nl$group), name = "Data source") +
  theme_bw(base_size = 9) +
  theme(legend.position = "top", legend.text = element_text(size = 8.5), legend.title = element_text(size = 8.5),
        axis.text = element_text(size = 8, color = "#1f1f1e"), plot.title = element_text(face = "bold", size = 9.5),
        panel.grid.minor = element_blank()) +
  labs(x = xlab, y = "Density")
combined <- (comparison_figure + labs(title = "a   Modelled soil sink, chamber records and tower flux")) /
  (flux_density_figure + labs(title = "b   All uplands")) +
  plot_layout(heights = c(1.55, 1))
ggsave(file.path(OUT, "figures", "fig3_total_flux_soilsink_comparison.png"), combined, width = 7.087, height = 8.4, units = "in", dpi = 300)
cat("ok\n")
