# flow.compare.CH4.old_new.R ---------------------------------------------------------------
# Compare CH4 gradient fluxes from the May 2026 methane workflow (old, filtered) with the
# Oct 2026 2021-2026 re-run (new: per-pair effective height fix in calc.stability.correction.R,
# K = NA where z - d <= z0, Eq. 7 WP). Run on the Mac (reads the MaloneLab server directly).
#
# Old : METHANE/NEON_GradientFlux_Data_Filter/SITES_<APP>_9min_FILTER_CH4.Rdata
# New : NEON_GradientFlux_EDI_2021_2026/<SITE>/<SITE>_<APP>_9min.df.final.csv (CH4 rows), filtered with
#       the same filter_fluxes() rule (dConc SNR >= 3, tracer SNR >= 3 for MBR, u* >= threshold).
# Matching: timeEndA.local is NOT unique (one A sample pairs with two B samples), so values are
#       compared only for (time, pair[, tracer]) keys that occur once in both runs.
# Output: CH4_old_vs_new_by_pair.csv (one row per site x approach x pair[x tracer]) in the CH4 folder.
# ---------------------------------------------------------------------------------------------
library(data.table)
DirFG  <- "/Volumes/MaloneLab/Research/FluxGradient"
DirNew <- file.path(DirFG, "NEON_GradientFlux_EDI_2021_2026")
DirOld <- file.path(DirFG, "METHANE/NEON_GradientFlux_Data_Filter")
snr <- 3
cut <- "2024-06-30 23:59:59"          # end of the old record
cols <- c("timeEndA.local","dLevelsAminusB","FG_mean","gas","dConc","dConc_sd","dConc.tracer","dConc.tracer_sd",
          "ustar_interp","ustar_threshold","TowerPosition_A","TowerPosition_B","TowerHeight_A","TowerHeight_B","tracer")

ccc <- function(x, y){ ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 10) return(NA_real_); 2*cov(x,y)/(var(x)+var(y)+(mean(x)-mean(y))^2) }

res <- list()
for (a in c("MBR","AE","WP")) {
  e <- new.env(); load(file.path(DirOld, sprintf("SITES_%s_9min_FILTER_CH4.Rdata", a)), e)
  OLD <- get(ls(e)[1], e)
  for (s in names(OLD)) {
    message(a, " ", s)
    o <- as.data.table(OLD[[s]])[gas == "CH4"]
    o[, t := format(timeEndA.local, "%Y-%m-%d %H:%M:%S")]
    f <- file.path(DirNew, s, sprintf("%s_%s_9min.df.final.csv", s, a))
    if (!file.exists(f)) next
    hdr <- names(fread(f, nrows = 0))
    n <- fread(f, select = intersect(cols, hdr))[gas == "CH4"]
    if (!"tracer" %in% names(n)) n[, tracer := NA_character_]
    if (a != "MBR") n[, `:=`(dConc.tracer = snr, dConc.tracer_sd = 1)]
    n[, t := substr(as.character(timeEndA.local), 1, 19)]
    n[, pass := TowerPosition_A != TowerPosition_B & abs(dConc)/dConc_sd >= snr &
                abs(dConc.tracer)/dConc.tracer_sd >= snr & ustar_interp >= ustar_threshold]
    n[is.na(pass), pass := FALSE]
    nf <- n[pass == TRUE]
    o1 <- o[, if (.N == 1) .SD, by = .(t, dLevelsAminusB)]
    trs <- if (a == "MBR") c("CO2","H2O") else NA_character_
    for (tr in trs) {
      nn <- if (is.na(tr)) n else n[tracer == tr]
      nft <- if (is.na(tr)) nf else nf[tracer == tr]
      n1 <- nn[, if (.N == 1) .SD, by = .(t, dLevelsAminusB)]
      m  <- merge(o1[, .(t, dLevelsAminusB, FG_old = FG_mean)], n1[, .(t, dLevelsAminusB, FG_new = FG_mean)],
                  by = c("t","dLevelsAminusB"), all.x = TRUE)
      for (p in sort(unique(c(o$dLevelsAminusB, nft$dLevelsAminusB)))) {
        mm <- m[dLevelsAminusB == p]; ok <- is.finite(mm$FG_old) & is.finite(mm$FG_new)
        op <- o[dLevelsAminusB == p]; np <- nft[dLevelsAminusB == p & t <= cut]
        res[[length(res)+1]] <- data.table(site = s, approach = a, tracer = tr, pair = p,
          hA = nn[dLevelsAminusB == p]$TowerHeight_A[1], hB = nn[dLevelsAminusB == p]$TowerHeight_B[1],
          canopy = paste(unique(op$Canopy_L1), collapse = "/"),
          n_old = sum(is.finite(op$FG_mean)), n_new_same_period = sum(is.finite(np$FG_mean)),
          n_new_2021_2026 = sum(is.finite(nft[dLevelsAminusB == p]$FG_mean)),
          n_matched = sum(ok),
          frac_old_now_NA = if (nrow(mm)) mean(is.finite(mm$FG_old) & !is.finite(mm$FG_new)) else NA_real_,
          ratio_new_old = if (sum(ok)) median(mm$FG_new[ok] / mm$FG_old[ok]) else NA_real_,
          r = if (sum(ok) > 10) cor(mm$FG_old[ok], mm$FG_new[ok]) else NA_real_,
          ccc = ccc(mm$FG_old, mm$FG_new),
          med_old = median(op$FG_mean, na.rm = TRUE), med_new = median(np$FG_mean, na.rm = TRUE),
          iqr_old = IQR(op$FG_mean, na.rm = TRUE),    iqr_new = IQR(np$FG_mean, na.rm = TRUE))
      }
    }
    rm(n, nf); gc()
  }
}
out <- rbindlist(res, fill = TRUE)
fwrite(out, file.path(DirFG, "METHANE", "CH4_old_vs_new_by_pair.csv"))

# Quick flags: pairs that disappeared, changed scale > 2x, or lost > 20 % of values
out[, flag := fcase(n_old > 0 & n_new_same_period == 0, "pair lost",
                    is.finite(ratio_new_old) & (ratio_new_old > 2 | ratio_new_old < 0.5), "scale changed >2x",
                    frac_old_now_NA > 0.2, ">20% now NA",
                    default = "")]
print(out[flag != "", .N, by = .(approach, canopy, flag)][order(approach, canopy, flag)])
