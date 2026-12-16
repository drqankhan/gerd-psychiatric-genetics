# Original-style Figure 5a-c Manhattan pairs, using inferred historical MTAG.
# These are reconstructed visualisations and are not the missing original files.
source("02_Data_Processing/00_config.R")
source("04_Main_Figures/35_plot_original_mtag.R")
plot_inferred_mtag <- function(paths = read_study_config(),
  input_dir = file.path(ensure_output_dir(paths), "inferred_original_mtag"),
  output_dir = file.path(ensure_output_dir(paths), "figure5_inferred")) {
  ids <- c("DGWAS-5560", "DGWAS-4096", "DGWAS-7100")
  inputs <- file.path(input_dir, paste0(ids, "_INFERRED_historical_mtag.tsv.gz"))
  targets <- file.path(output_dir, paste0("Figure5_INFERRED_", ids, ".png"))
  if (!all(file.exists(inputs))) stop("Run 09_Documentation/Prior_audits/14_reconstruct_original_mtag.R first.", call. = FALSE)
  if (any(file.exists(targets))) stop("Output already exists; choose an empty output directory.", call. = FALSE)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(ids)) plot_one_historical_mtag(inputs[i], ids[i], targets[i])
  message("Wrote three inferred Figure 5 Manhattan pairs to ", output_dir)
  invisible(targets)
}
if (sys.nframe() == 0L) plot_inferred_mtag()
