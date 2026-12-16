# Replot original Figure 3a from the saved 18-row figure table; no MR model is fitted.
source("02_Data_Processing/00_config.R")
plot_original_mr <- function(paths = read_study_config()) {
  if (!file.exists(paths$original_figure3a)) stop("Original Figure 3a table is missing.", call. = FALSE)
  d <- read.csv(paths$original_figure3a, check.names = FALSE, stringsAsFactors = FALSE)
  cols <- c("pair_id", "direction", "exposure_lbl", "outcome_lbl", "nsnp", "pval", "effect", "ci_low", "ci_high", "table_estimate", "p_text", "y", "sig")
  if (nrow(d) != 18L || !all(cols %in% names(d)) || anyDuplicated(d[c("pair_id", "direction")])) stop("Unexpected original MR table; inspect before plotting.", call. = FALSE)
  if (any(!is.finite(d$effect) | !is.finite(d$ci_low) | !is.finite(d$ci_high) | d$ci_low > d$effect | d$ci_high < d$effect)) stop("Invalid MR effect/interval.", call. = FALSE)
  d <- d[order(-d$y), ]; pairs <- unique(d$pair_id); palette <- c("#D55E00", "#E69F00", "#8E1B54", "#167C3B", "#79C3E8", "#93972D", "#DEC765", "#811C0E", "#5D9BD3")
  col <- palette[match(d$pair_id, pairs)]; top <- max(d$y) + 1.3; lo <- min(d$y) - 0.6
  draw <- function() {
    layout(matrix(c(1, 2), 1), widths = c(2.2, 1))
    par(mar = c(2.4, .5, 1.2, .2), xaxs = "i", yaxs = "i")
    plot(NA, xlim = c(0, 1), ylim = c(lo, top), axes = FALSE, xlab = "", ylab = "")
    xx <- c(.02, .25, .48, .62, .99); headers <- c("Exposure", "Outcome", "SNP", "Estimate (95% CI)", "P value")
    for (j in seq_along(xx)) text(xx[j], top, headers[j], adj = c(if (j == 5) 1 else 0, 1), font = 2, cex = .75)
    for (i in seq_len(nrow(d))) {
      text(xx[1], d$y[i], d$exposure_lbl[i], adj = 0, cex = .72); text(xx[2], d$y[i], d$outcome_lbl[i], adj = 0, cex = .72)
      text(xx[3], d$y[i], d$nsnp[i], adj = 0, cex = .72); text(xx[4], d$y[i], d$table_estimate[i], adj = 0, cex = .72); text(xx[5], d$y[i], d$p_text[i], adj = 1, cex = .72)
    }
    abline(h = seq(16.5, 2.5, by = -2), col = "grey75", lwd = .6)
    par(mar = c(2.4, .2, 1.2, .5), xaxs = "i", yaxs = "i")
    xlim <- range(c(.6, 1.8, d$ci_low, d$ci_high))
    plot(NA, xlim = xlim, ylim = c(lo, top), axes = FALSE, xlab = "Displayed effect", ylab = "")
    abline(h = seq(16.5, 2.5, by = -2), col = "grey75", lwd = .6); abline(v = 1, col = "grey45", lwd = .9)
    segments(d$ci_low, d$y, d$ci_high, d$y, col = col, lwd = 1.4); points(d$effect, d$y, pch = 19, col = col, cex = .7)
    axis(1, cex.axis = .7); box(bty = "l")
  }
  out <- ensure_output_dir(paths); p <- file.path(out, "Figure3a_original_reported_values.pdf")
  if (file.exists(p)) stop("Output already exists; preserve or remove it before rerunning: ", p, call. = FALSE)
  pdf(p, width = 12, height = 8, useDingbats = FALSE); on.exit(dev.off(), add = TRUE); draw()
  message("Wrote ", p, "; this replots historical values and does not refit MR.")
  invisible(d)
}
if (sys.nframe() == 0L) plot_original_mr()
