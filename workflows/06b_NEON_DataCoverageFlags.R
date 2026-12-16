# 06b_NEON_DataCoverageFlags.R
# Site data-coverage flags (reviewer R1 #3), from step 05/06 outputs; runs after 06, before 08.
# Observed share of all half-hours in the site's ERA5 years (06), and how much of the annual x diel
# cycle is observed (calendar months; month x half-hour cells of 12 x 48 = 576; from 05's model data).
#   Limited data : < 12 calendar months observed, or < 10% of month x half-hour cells observed
#   Low coverage : < 1% of half-hours observed (whole annual and diel cycle still observed)
# Sites stay in every analysis; the flag only marks them in tables and figures (e.g. Figure 1).
# Output: OUTPUT/NEON_site_data_coverage_flags.csv
suppressPackageStartupMessages({ library(dplyr); library(data.table) })
if (!exists("localdir.ch4")) localdir.ch4 <- Sys.getenv("LOCALDIR_CH4", "/Volumes/MaloneLab/Research/FluxGradient/METHANE")
setwd(localdir.ch4)

by_year <- read.csv("OUTPUT/NEON_ERA5_gapfilled_annual_budget_by_year.csv")
obs <- fread("OUTPUT/30min_ch4_model_data.csv", select = c("SITE_ID", "month", "hour_num", "CH4_mgC_30min"))[is.finite(CH4_mgC_30min)]

site_coverage_flags <- by_year %>%
  group_by(SITE_ID) %>%
  summarise(n_observed = sum(n_observed, na.rm = TRUE), n_30min = sum(n_30min, na.rm = TRUE),
            mean_observed_coverage_pct = 100 * mean(observed_coverage, na.rm = TRUE), .groups = "drop") %>%
  left_join(obs[, .(months_observed = uniqueN(month),
                    month_halfhour_cells_pct = 100 * uniqueN(paste(month, hour_num)) / 576), by = SITE_ID],
            by = "SITE_ID") %>%
  mutate(data_flag = case_when(
    months_observed < 12 | month_halfhour_cells_pct < 10 ~ "Limited data",
    mean_observed_coverage_pct < 1                        ~ "Low coverage",
    TRUE                                                  ~ "OK"))

write.csv(site_coverage_flags, "OUTPUT/NEON_site_data_coverage_flags.csv", row.names = FALSE)
print(site_coverage_flags %>% filter(data_flag != "OK") %>% arrange(data_flag, SITE_ID), n = 50)
message("Data-coverage flags: ", paste(names(table(site_coverage_flags$data_flag)),
        table(site_coverage_flags$data_flag), sep = " = ", collapse = "; "))
