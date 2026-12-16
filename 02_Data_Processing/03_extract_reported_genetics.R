# Extract aggregate selected heritability and global correlation values only.
source("02_Data_Processing/00_config.R")
extract_original_global_genetics <- function(paths = read_study_config(), destination = file.path(ensure_output_dir(paths), "genetics_extract")) {
  base <- file.path(paths$figures_root, "Figures for supergnova 03-2026/Supp data/supp_fig9_separate_trimmed_axes")
  gp <- file.path(base, "Supplementary_Table_9_global_rg_all.csv"); hp <- file.path(base, "Supplementary_Table_10_h2_all.csv")
  if (!file.exists(gp) || !file.exists(hp)) stop("Original global genetics tables missing.", call. = FALSE)
  rg <- read.csv(gp, check.names = FALSE, stringsAsFactors = FALSE); h2 <- read.csv(hp, check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("Trait ID", "Included in Fig. 5")
  if (!all(required %in% names(rg)) || !all(c(required, "GERD") %in% names(h2))) stop("Unexpected original columns.", call. = FALSE)
  rg <- rg[rg[["Included in Fig. 5"]] == "Yes", , drop = FALSE]; h2 <- h2[h2[["Included in Fig. 5"]] == "Yes" | h2$GERD == "Yes", , drop = FALSE]
  if (nrow(rg) != 10L || nrow(h2) != 11L || anyDuplicated(rg[["Trait ID"]]) || anyDuplicated(h2[["Trait ID"]]) || !all(rg[["Trait ID"]] %in% h2[["Trait ID"]])) stop("Original selected trait mismatch.", call. = FALSE)
  if (!dir.exists(destination)) dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  targets <- file.path(destination, c("figure4_original_global.csv", "figure4_original_heritability.csv"))
  if (any(file.exists(targets))) stop("Output exists; choose an empty destination.", call. = FALSE)
  write.csv(rg, targets[1], row.names = FALSE, na = ""); write.csv(h2, targets[2], row.names = FALSE, na = "")
  message("Extracted 10 original global correlations and 11 heritability values."); invisible(targets)
}
if (sys.nframe() == 0L) extract_original_global_genetics()
