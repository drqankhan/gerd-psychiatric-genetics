# Original-article reconstruction entry point. Run from the repository root.
# This does not execute unverified historical drivers or inferred analyses.
source("02_Data_Processing/00_config.R")
original_workflow_plan <- function() {
  data.frame(order = seq_len(12),
    step = c("Locate authorised source data", "Cohort and Cox models", "Original bidirectional MR", "Original mediation analysis", "Global and local genetics", "Original MTAG", "Fine-mapping and colocalisation", "SMR", "Redraw Figures 2 and 3a", "Redraw Figure 4 global values", "Redraw Figure 5d/e", "Supplementary figures and tables"),
    status = c("LOCAL_INPUTS_REQUIRED", rep("ORIGINAL_DRIVER_OR_INPUTS_UNVERIFIED", 7), rep("REPORTED_VALUES_ONLY", 3), "MAPPING_INCOMPLETE"),
    stringsAsFactors = FALSE)
}
run_all <- function(paths = read_study_config(), run_name = NULL) {
  plan <- original_workflow_plan(); print(plan, row.names = FALSE)
  if (is.null(run_name)) run_name <- paste0("run_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  if (length(run_name) != 1L || !grepl("^[A-Za-z0-9_-]+$", run_name)) stop("Invalid run name.", call. = FALSE)
  run_dir <- file.path(paths$output_root, run_name)
  if (file.exists(run_dir)) stop("Run directory exists; choose a fresh name: ", run_dir, call. = FALSE)
  if (!dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)) stop("Cannot create run directory.", call. = FALSE)
  paths$output_root <- run_dir
  source("02_Data_Processing/01_check_original_inputs.R", local = FALSE)
  input_status <- check_original_inputs(paths)
  write.csv(input_status, file.path(run_dir, "input_status.csv"), row.names = FALSE)
  # Replots are created from saved original aggregate values, not newly fitted models.
  tasks <- list(
    figure2 = c("04_Main_Figures/40_plot_original_cohort_figure.R", "plot_original_cohort_figure"),
    figure3a = c("04_Main_Figures/31_plot_original_mr_figure.R", "plot_original_mr"),
    figure4_global = c("04_Main_Figures/37_plot_original_figure4_global.R", "plot_original_global_genetics"),
    figure5d = c("04_Main_Figures/33_plot_original_figure5d.R", "plot_original_figure5d"),
    figure5e = c("04_Main_Figures/36_plot_original_figure5e.R", "plot_original_figure5e")
  )
  records <- list()
  for (name in names(tasks)) {
    task <- tasks[[name]]; status <- "REPORTED_VALUES_REDRAWN"; detail <- "Replot only; not a model refit or full composite figure."
    tryCatch({ source(task[1], local = FALSE); get(task[2], mode = "function")(paths = paths) },
      error = function(e) { status <<- "ERROR"; detail <<- conditionMessage(e) })
    records[[name]] <- data.frame(component = name, status = status, detail = detail)
  }
  # Use the adapted original Figure 5 plotting code, never inferred trait files.
  ids <- c("DGWAS-5560", "DGWAS-4096", "DGWAS-7100")
  labels <- c("Depression", "Sleep disorders", "Anxiety disorders")
  available <- vapply(ids, function(id) {f <- paths$original_mtag[[id]]; !is.null(f) && nzchar(f) && file.exists(f)}, logical(1))
  # A checksum is available for the historically recovered depression file.
  # Sleep/anxiety file identity cannot yet be automatically established.
  identity <- rep("UNVERIFIED", length(ids)); names(identity) <- ids
  plot_paths <- paths
  if (available[1]) {
    actual <- unname(tools::md5sum(paths$original_mtag[[ids[1]]]))
    identity[1] <- if (identical(tolower(actual), "e5f5c1bcb74a6a32aa36eae50592a11b")) "VERIFIED" else "MISMATCH"
    if (identity[1] == "MISMATCH") plot_paths$original_mtag[[ids[1]]] <- ""
  }
  plotted <- character(); figure5_error <- NULL
  if (any(available & identity != "MISMATCH")) {
    tryCatch({
      source("04_Main_Figures/39_original_mtag_plot_adapted.R", local = FALSE)
      plotted <- run_original_figure5_plot(plot_paths, output_dir = file.path(run_dir, "Figure5_original_source"))
    }, error = function(e) figure5_error <<- conditionMessage(e))
  }
  for (i in seq_along(ids)) {
    status <- "BLOCKED"; detail <- "Original full trait output is not configured or available."
    if (available[i] && identity[i] == "MISMATCH") {status <- "INPUT_IDENTITY_MISMATCH"; detail <- "Configured depression file does not match the recorded historical MD5; not plotted."}
    else if (available[i] && !is.null(figure5_error)) {status <- "ERROR"; detail <- figure5_error}
    else if (available[i] && labels[i] %in% plotted) {
      status <- if (identity[i] == "VERIFIED") "HISTORICAL_OUTPUT_REDRAWN" else "CONFIGURED_OUTPUT_REDRAWN_SOURCE_UNVERIFIED"
      detail <- if (identity[i] == "VERIFIED") "Historical source checksum matched; adapted original plotting code, no model refit." else "Configured file plotted; original-source identity is unverified."
    }
    else if (available[i]) {status <- "ERROR"; detail <- "Configured trait file produced no plot; check input/QC."}
    records[[paste0("figure5_", ids[i])]] <- data.frame(component = paste0("figure5_", ids[i]), status = status, detail = detail)
  }
  remaining <- c("cohort_and_cox", "bidirectional_MR_models", "mediation_models", "local_genetics", "historical_MTAG_models", "fine_mapping_and_colocalisation_models", "SMR_models", "supplementary_figures_and_tables")
  for (name in remaining) records[[name]] <- data.frame(component = name, status = "NOT_RUN_UNVERIFIED_INPUT_OR_DRIVER", detail = "See 09_Documentation/reproducibility_report.md and artifact mappings.")
  result <- do.call(rbind, records); rownames(result) <- NULL
  write.csv(result, file.path(run_dir, "execution_status.csv"), row.names = FALSE)
  message("Results and status: ", run_dir)
  message("Partial run: the original article is not fully reproduced; review execution_status.csv.")
  invisible(result)
}
if (sys.nframe() == 0L) {
  if ("--plan" %in% commandArgs(trailingOnly = TRUE)) print(original_workflow_plan(), row.names = FALSE)
  else {
    result <- run_all()
    if (any(result$status %in% c("BLOCKED", "ERROR", "INPUT_IDENTITY_MISMATCH", "CONFIGURED_OUTPUT_REDRAWN_SOURCE_UNVERIFIED", "NOT_RUN_UNVERIFIED_INPUT_OR_DRIVER"))) quit(status = 2L)
  }
}
