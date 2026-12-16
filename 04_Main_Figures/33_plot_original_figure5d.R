# Replot the historical Figure 5d marker Z scores from the preserved workbook.
# These are original selected markers, not re-estimated or newly validated fine maps.
source("02_Data_Processing/00_config.R")
plot_original_figure5d <- function(paths = read_study_config()) {
  if (file.exists(paths$original_figure5de)) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl.", call. = FALSE)
    d <- as.data.frame(readxl::read_excel(paths$original_figure5de, sheet = "Plot_Data"))
  } else {
    d <- read.csv("01_Source_Data/Reported_results/figure5d_original.csv", stringsAsFactors = FALSE)
  }
  required <- c("DGWAS_ID", "SNPID", "Plot_order", "Position_Mb_value", "MTAG_Zscore_value", "Figure_title")
  if (!all(required %in% names(d)) || nrow(d) != 19L || any(!is.finite(d$MTAG_Zscore_value))) stop("Unexpected historical Figure 5d workbook.", call. = FALSE)
  ids <- c("DGWAS-5560", "DGWAS-120", "DGWAS-166"); cols <- c("#4378b3", "#c44e52", "#55a868")
  if (!identical(as.integer(table(factor(d$DGWAS_ID, levels = ids))), c(3L, 8L, 8L))) stop("Unexpected historical marker counts.", call. = FALSE)
  draw <- function() {
    par(mfrow = c(1, 3), mar = c(7.5, 3.8, 2.3, .7), mgp = c(2.2, .55, 0), tcl = -.2)
    for (i in seq_along(ids)) {
      x <- d[d$DGWAS_ID == ids[i], ]; x <- x[order(x$Plot_order), ]; z <- x$MTAG_Zscore_value; ylim <- range(c(-10, 10, z)) + c(-1, 1)
      plot(seq_len(nrow(x)), z, type = "n", ylim = ylim, xaxt = "n", xlab = "", ylab = "MTAG Z score", main = x$Figure_title[1], cex.main = .85)
      abline(h = pretty(ylim), col = "grey85", lty = 3); abline(h = 0, col = "grey55", lty = 2)
      segments(seq_len(nrow(x)), 0, seq_len(nrow(x)), z, col = cols[i], lwd = 1.4); points(seq_len(nrow(x)), z, pch = 21, bg = cols[i])
      axis(1, at = seq_len(nrow(x)), labels = paste0(x$SNPID, "\n", sprintf("%.3f Mb", x$Position_Mb_value)), las = 2, cex.axis = .55, tick = FALSE)
    }
  }
  out <- ensure_output_dir(paths); p <- file.path(out, "Figure5d_original_reported_values.pdf")
  if (file.exists(p)) stop("Output already exists: ", p, call. = FALSE)
  pdf(p, width = 15, height = 5.3, useDingbats = FALSE); on.exit(dev.off(), add = TRUE); draw(); message("Wrote ", p)
  invisible(d)
}
if (sys.nframe() == 0L) plot_original_figure5d()
