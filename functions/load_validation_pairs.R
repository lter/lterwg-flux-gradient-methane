# Shared input and provenance for downstream validation analyses.
load_validation_pairs <- function(root = Sys.getenv("LOCALDIR_FLUXGRADIENT", "/Volumes/MaloneLab/Research/FluxGradient")) {
  path <- file.path(Sys.getenv("LOCALDIR_VAL", file.path(root, "Validation_Sites")),
                    "OUTPUT", "VAL_FG_vs_EC_30min.csv")
  if (!file.exists(path)) stop("Run the validation workflow first; missing ", path)
  path <- normalizePath(path, mustWork = TRUE)
  data <- read.csv(path)
  required <- c("SITE_ID", "Year", "month", "doy", "CH4_FG_mgC_30min", "CH4_EC_mgC_30min")
  missing <- setdiff(required, names(data))
  if (length(missing)) stop("Validation input lacks columns: ", paste(missing, collapse = ", "))
  paired <- is.finite(data$CH4_FG_mgC_30min) & is.finite(data$CH4_EC_mgC_30min)
  if (!any(paired)) stop("No finite FG/EC pairs in ", path)
  expected <- c("SE-Sto", "SE-Svb", "US-Uaf")
  if (!all(expected %in% data$SITE_ID[paired])) stop("Validation pairs missing one or more expected towers")
  provenance <- data.frame(input_file = path, md5 = unname(tools::md5sum(path)),
    modified_utc = format(file.info(path)$mtime, tz = "UTC", usetz = TRUE),
    rows = nrow(data), finite_pairs = sum(paired),
    sites = paste(sort(unique(data$SITE_ID[paired])), collapse = ";"))
  message("Validation input: ", path, " (", sum(paired), " pairs; MD5 ", provenance$md5, ")")
  list(data = data, provenance = provenance)
}
