# Verify the path-safe Figure 5 adaptation retains the original plotting functions
# and scientific/visual settings without executing the original unsafe script.
original <- parse("09_Documentation/Historical_R/011_fig5_mtag_plot.R")
adapted <- parse("04_Main_Figures/39_original_mtag_plot_adapted.R")
assignments <- function(expressions) {
  out <- list()
  for (e in expressions) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.symbol(e[[2]])) out[[as.character(e[[2]])]] <- e[[3]]
  }
  out
}
a <- assignments(original); top <- assignments(adapted)
if (is.null(top$run_original_figure5_plot)) stop("Adapted runner missing.")
b <- assignments(as.list(top$run_original_figure5_plot[[3]])[-1])
fun_names <- names(a)[vapply(a, function(x) is.call(x) && identical(x[[1]], as.name("function")), logical(1))]
settings <- c("selected_config", "TRAIT_COLORS", "LEAD_COL", "genomewide_p", "suggestive_p", "lead_window_kb", "lead_p_threshold", "thin_keep_p", "thin_frac_other", "png_dpi", "trait_ann_cfg", "legend_line_len_rel", "legend_text_gap_rel", "lead_text_gap_rel")
needed <- c(fun_names, settings)
if (length(fun_names) < 3L || !all(needed %in% names(b))) stop("Original function or setting missing from adapted script.")
for (n in needed) if (!identical(a[[n]], b[[n]])) stop("Adapted expression differs from original: ", n)
cat("PASS:", length(fun_names), "original plotting functions and", length(settings), "settings match the archived script.\n")
