# File existence only; no individual-level data are read or written.
source("02_Data_Processing/00_config.R")
check_original_inputs <- function(paths = read_study_config()) {
  labels <- c("article root", "figure sources", "initial draft", "Z data", "GTEx archives", "UKB raw folder", "original Figure 3a table", "original Figure 5d/e workbook", "original colocalisation results", paste("original MTAG", names(paths$original_mtag)))
  targets <- c(paths$article_root, paths$figures_root, paths$initial_draft_root, paths$z_data_root, paths$gtex_root, paths$ukb_raw_root, paths$original_figure3a, paths$original_figure5de, paths$original_coloc_root, unname(paths$original_mtag))
  available <- nzchar(targets) & file.exists(targets)
  data.frame(source = labels, status = ifelse(available, "available", "missing_or_not_configured"), stringsAsFactors = FALSE)
}
if (sys.nframe() == 0L) print(check_original_inputs(), row.names = FALSE)
