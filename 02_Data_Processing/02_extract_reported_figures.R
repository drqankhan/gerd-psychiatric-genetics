# Extract aggregate figure data from original author outputs; no participant data.
source("02_Data_Processing/00_config.R")
source("05_Main_Tables/34_check_original_coloc.R")
extract_original_figure_data <- function(paths = read_study_config(), destination = file.path(ensure_output_dir(paths), "reported_extract")) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl.", call. = FALSE)
  if (!file.exists(paths$original_figure3a) || !file.exists(paths$original_figure5de)) stop("Original source table or workbook missing.", call. = FALSE)
  if (!dir.exists(destination)) dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  targets <- file.path(destination, c("figure3a_original.csv", "figure5d_original.csv", "figure5e_original.csv", "figure5f_original_summary.csv"))
  if (any(file.exists(targets))) stop("Output exists; choose an empty destination.", call. = FALSE)
  mr <- read.csv(paths$original_figure3a, check.names = FALSE, stringsAsFactors = FALSE)
  d <- as.data.frame(readxl::read_excel(paths$original_figure5de, sheet = "Plot_Data"))
  e <- as.data.frame(readxl::read_excel(paths$original_figure5de, sheet = "Panel_E_Long", skip = 2))
  f <- check_original_coloc(paths)
  if (nrow(mr) != 18L || nrow(d) != 19L || nrow(e) != 30L || nrow(f) != 3L) stop("Unexpected source table dimensions.", call. = FALSE)
  # Retain exact reported results and remove source-file path columns from public tables.
  d <- d[, setdiff(names(d), c("Position_Mb_formula", "MTAG_Zscore_formula", "Display_label", "Source_file")), drop = FALSE]
  e <- e[, c("Trait", "DGWAS_ID", "Tissue", "Prioritized_genes", "Trait_total_n"), drop = FALSE]
  write.csv(mr, targets[1], row.names = FALSE, na = ""); write.csv(d, targets[2], row.names = FALSE, na = "")
  write.csv(e, targets[3], row.names = FALSE, na = ""); write.csv(f, targets[4], row.names = FALSE, na = "")
  message("Extracted 18 MR rows, 19 fine-mapping marker rows, 30 tissue cells and three coloc summaries.")
  invisible(targets)
}
if (sys.nframe() == 0L) extract_original_figure_data()
