# Redraw the original Figure 2 aggregate Cox results; no model is fitted.
source("02_Data_Processing/00_config.R")
plot_original_cohort_figure <- function(paths = read_study_config(),
  source_file = "01_Source_Data/Reported_results/figure2_original.csv") {
  if (!file.exists(source_file)) stop("Original Figure 2 aggregate table is missing.", call. = FALSE)
  d <- read.csv(source_file, stringsAsFactors = FALSE)
  cols <- c("outcome", "model", "hr", "lcl", "ucl", "p_value", "n", "events", "sig")
  if (nrow(d) != 18L || !all(cols %in% names(d)) || length(unique(d$outcome)) != 9L || anyDuplicated(d[c("outcome", "model")])) stop("Unexpected Figure 2 data.", call. = FALSE)
  if (any(!is.finite(d$hr) | !is.finite(d$lcl) | !is.finite(d$ucl) | d$lcl > d$hr | d$ucl < d$hr)) stop("Invalid HR or confidence interval.", call. = FALSE)
  order <- unique(d$outcome); labels <- order; labels[labels == "MDD (ICD-10)"] <- "Major depressive\ndisorder"
  colors <- c(Adjusted = "#E64B35", Unadjusted = "#2C7FB8")
  xhr <- function(x) 24 + (x - 1) * 29
  draw <- function() {
    par(mar = c(1, .2, .5, .2), xaxs = "i", yaxs = "i")
    plot(NA, xlim = c(0, 100), ylim = c(-.5, 11), axes = FALSE, xlab = "", ylab = "")
    for (x in c(1, 1.5, 2)) segments(xhr(x), .65, xhr(x), 10.3, col = if (x == 1) "grey55" else "grey88", lty = if (x == 1) 2 else 1)
    points(c(25, 25), c(10.65, 10.35), col = colors[c("Adjusted", "Unadjusted")], pch = 19, cex = 1.1)
    text(c(27, 27), c(10.65, 10.35), c("Adjusted", "Unadjusted"), adj = 0, cex = .85)
    text(c(64, 80, 88, 98), rep(10.65, 4), c("HR (95% CI)", "p-value", "Events", "N"), font = 2, cex = .9, adj = c(0, .5))
    for (i in seq_along(order)) {
      y <- 10 - i; text(22, y, labels[i], adj = 1, cex = .78)
      for (j in 1:2) {
        model <- c("Adjusted", "Unadjusted")[j]; r <- d[d$outcome == order[i] & d$model == model, , drop = FALSE]
        if (nrow(r) != 1L) stop("Missing model row.")
        yy <- y + if (j == 1) .14 else -.14
        segments(xhr(r$lcl), yy, xhr(r$ucl), yy, col = colors[[model]], lwd = 2)
        points(xhr(r$hr), yy, col = colors[[model]], pch = 19, cex = 1)
        text(64, yy, sprintf("%.2f (%.2f–%.2f)", r$hr, r$lcl, r$ucl), adj = 0, cex = .75)
        text(80, yy, r$sig, cex = .75); text(88, yy, format(r$events, big.mark = ",", scientific = FALSE), cex = .75)
        text(98, yy, format(r$n, big.mark = ",", scientific = FALSE), adj = 1, cex = .75)
      }
    }
    segments(xhr(1) - 1, .65, xhr(2.4), .65); segments(xhr(1) - 1, .65, xhr(1) - 1, 10.3)
    for (x in c(1, 1.5, 2)) { segments(xhr(x), .65, xhr(x), .57); text(xhr(x), .35, sprintf("%.1f", x), cex = .75) }
    text(xhr(1.7), .05, "Hazard ratio", cex = .85)
    text(24, -.25, "*** P<0.001; Events = incident psychiatric cases; N = participants", adj = 0, cex = .67)
  }
  out <- ensure_output_dir(paths); p <- file.path(out, "Figure2_original_reported_values.pdf")
  if (file.exists(p)) stop("Output already exists: ", p, call. = FALSE)
  pdf(p, width = 13, height = 11, useDingbats = FALSE); on.exit(dev.off(), add = TRUE); draw()
  message("Wrote ", p, "; this redraws historical Cox results and does not refit models.")
  invisible(d)
}
if (sys.nframe() == 0L) plot_original_cohort_figure()
