# Extract aggregate Figure 2 Cox results from the identified historical workbook.
# This does not read participant records or refit the Cox models.
extract_original_figure2 <- function(workbook = "01_Source_Data/Local_restricted/original_aggregates/Figure2_Cox_results.xlsx", output_file) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl.", call. = FALSE)
  if (!file.exists(workbook)) stop("Original aggregate Cox workbook not found: ", workbook, call. = FALSE)
  if (missing(output_file) || file.exists(output_file)) stop("Provide a new output file; existing files are not overwritten.", call. = FALSE)
  d <- as.data.frame(readxl::read_excel(workbook))
  columns <- c("outcome", "model", "hr", "lcl", "ucl", "p_value", "n", "events", "sig")
  if (nrow(d) != 18L || !all(columns %in% names(d)) || anyDuplicated(d[c("outcome", "model")])) stop("Unexpected original Cox-results workbook.", call. = FALSE)
  d <- d[, columns, drop = FALSE]
  if (length(unique(d$outcome)) != 9L || !setequal(unique(d$model), c("Adjusted", "Unadjusted"))) stop("Unexpected Figure 2 outcomes or models.", call. = FALSE)
  if (!dir.exists(dirname(output_file))) dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  write.csv(d, output_file, row.names = FALSE, na = "")
  invisible(d)
}
