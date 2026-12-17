# Fig. 3 (updated): ecosystem-scale total CH4 flux (71 towers) vs chamber and
# process-model (MeMo v1.0) estimates of the upland soil sink.
# Same plotting style as workflows/09_NEON_FLUXNETComparison.R.
suppressMessages({library(ggplot2);library(dplyr);library(patchwork);library(scales)})
d <- read.csv("fig3_long.csv")
eco_levels <- c("Forest","Shrubland","Grassland/Savanna","Arid","All Upland")
row_levels <- c("Chambers","Process model","GF towers","EC towers")
sink_threshold <- 1; source_threshold <- 5   # class thresholds used in the paper
d_all <- d %>% distinct(rec, source_row, .keep_all = TRUE) %>% mutate(ecosystem_group = "All Upland")
bar <- bind_rows(d, d_all) %>%
  mutate(ecosystem_group = factor(ecosystem_group, levels = eco_levels),
         source_row = factor(source_row, levels = row_levels),
         sign_class = factor(ifelse(flux < 0, "Sink", ifelse(flux > 0, "Source", "Fluctuating")),
                             levels = c("Sink","Fluctuating","Source")))
sign_colors      <- c("Sink" = "#2166AC", "Fluctuating" = "grey35", "Source" = "#B2182B")
sign_colors_dark <- c("Sink" = "#0A3161", "Fluctuating" = "grey15", "Source" = "#7A1216")
xbreaks <- c(-20, -5, -1, -0.1, 0, 0.1, 1, 5, 10, 100)
zones <- list(
  annotate("rect", xmin = -Inf, xmax = -sink_threshold, ymin = -Inf, ymax = Inf, fill = "#2166AC", alpha = 0.30),
  annotate("rect", xmin = -sink_threshold, xmax = 0, ymin = -Inf, ymax = Inf, fill = "#BFDDF5", alpha = 0.52),
  annotate("rect", xmin = 0, xmax = source_threshold, ymin = -Inf, ymax = Inf, fill = "#F5C0BD", alpha = 0.48),
  annotate("rect", xmin = source_threshold, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "#B2182B", alpha = 0.28),
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.5),
  geom_vline(xintercept = c(-sink_threshold, source_threshold), linetype = "dotted", color = "grey45", linewidth = 0.4))
xscale <- scale_x_continuous(trans = pseudo_log_trans(sigma = 0.01), breaks = xbreaks, labels = as.character(xbreaks))
xbA <- c(-10, -1, -0.1, 0, 0.1, 1, 10, 100)
xscaleA <- scale_x_continuous(trans = pseudo_log_trans(sigma = 0.01), breaks = xbA, labels = as.character(xbA))
xlab <- expression("Daily CH"[4] * " flux (mg C m"^-2 * " d"^-1 * "; pseudo-log scale)")
n_lab <- bar %>% count(ecosystem_group, source_row)
comparison_figure <- ggplot() + zones +
  geom_boxplot(data = bar, aes(x = flux, y = source_row, fill = sign_class, color = sign_class),
               orientation = "y", width = 0.6, linewidth = 0.4, alpha = 0.85,
               outlier.size = 1.2, outlier.alpha = 0.6, position = position_identity()) +
  geom_text(data = n_lab, aes(x = -Inf, y = source_row, label = paste0("n = ", n)),
            hjust = -0.1, vjust = -1.25, size = 2.7, color = "grey20") +
  facet_wrap(~ ecosystem_group, ncol = 3, drop = FALSE) +
  scale_fill_manual(values = sign_colors, breaks = c("Sink","Source"), name = "Flux direction") +
  scale_color_manual(values = sign_colors_dark, breaks = c("Sink","Source"), guide = "none") +
  xscaleA + scale_y_discrete(limits = rev(row_levels), drop = FALSE) +
  labs(x = xlab, y = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.justification = "center",
        plot.margin = margin(t = 5, r = 15, b = 5, l = 5),
        axis.title = element_text(size = 12), axis.text = element_text(size = 10),
        axis.text.y = element_text(size = 9),
        strip.background = element_rect(fill = "black", color = NA),
        strip.text = element_text(face = "bold", size = 12, color = "white"),
        panel.spacing = unit(1, "lines"), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
# B: towers vs chambers, all uplands
dens <- d %>% distinct(rec, source_row, .keep_all = TRUE) %>%
  filter(source_row != "Process model") %>%
  mutate(group = ifelse(source_row == "Chambers", "Chambers", "Towers"))
dens$group <- factor(dens$group, levels = c("Towers","Chambers"))
cols <- c("Towers" = "maroon", "Chambers" = "navy")
nl <- dens %>% count(group) %>% mutate(label = paste0(group, "\n(n = ", n, ")"))
rng <- range(dens$flux); pslog <- pseudo_log_trans(sigma = 0.01)
zm <- function(lo, hi) pslog$inverse(mean(pslog$transform(c(lo, hi))))
zx <- c(zm(rng[1], -sink_threshold), zm(-sink_threshold, 0), zm(0, source_threshold), zm(source_threshold, rng[2]))
flux_density_figure <- ggplot(dens, aes(x = flux, fill = group, color = group)) + zones +
  annotate("text", x = zx, y = Inf, label = c("Strong-sink","Weak-sink","Weak-source","Strong-source"),
           vjust = 1.3, size = 3.2, fontface = "bold", color = "grey15") +
  geom_density(alpha = 0.35, linewidth = 1.0, trim = FALSE) + xscale +
  scale_fill_manual(values = cols, labels = setNames(nl$label, nl$group), name = "Data source") +
  scale_color_manual(values = cols, labels = setNames(nl$label, nl$group), name = "Data source") +
  theme_bw(base_size = 11) +
  theme(legend.position = "top", legend.text = element_text(size = 10), legend.title = element_text(size = 11),
        panel.grid.minor = element_blank()) +
  labs(x = xlab, y = "Density")
combined <- (comparison_figure + labs(tag = "A.") + theme(plot.tag = element_text(size = 14, face = "bold"))) /
  (flux_density_figure + labs(tag = "B.") + theme(plot.tag = element_text(size = 14, face = "bold"))) +
  plot_layout(heights = c(1.5, 1))
ggsave("FIGURE3_total_flux_soilsink_comparison.png", combined, width = 10, height = 10.5, units = "in", dpi = 300)
cat("ok\n")
