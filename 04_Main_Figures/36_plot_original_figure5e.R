# Replot original aggregate tissue counts; the n labels sum 49 tissue counts.
source("02_Data_Processing/00_config.R")
plot_original_figure5e <- function(paths = read_study_config(), source_file = "01_Source_Data/Reported_results/figure5e_original.csv") {
  if (!file.exists(source_file)) stop("Original aggregate Figure 5e table missing.", call. = FALSE)
  d <- read.csv(source_file, stringsAsFactors = FALSE)
  if (nrow(d) != 30L || !all(c("Trait", "DGWAS_ID", "Tissue", "Prioritized_genes", "Trait_total_n") %in% names(d))) stop("Unexpected Figure 5e table.", call. = FALSE)
  ids <- c("DGWAS-5560", "DGWAS-120", "DGWAS-166"); tissues <- unique(d$Tissue)
  if (length(tissues) != 10L || anyDuplicated(d[c("DGWAS_ID", "Tissue")])) stop("Unexpected tissue/trait keys.", call. = FALSE)
  draw <- function() {
    par(mar = c(5, 13, 3, 3)); plot(NA, xlim = c(.5, 3.5), ylim = c(.5, 10.5), axes = FALSE, xlab = "Trait", ylab = "", xaxs = "i", yaxs = "i")
    palette <- colorRampPalette(c("#F7FBFF", "#BDD7E7", "#6BAED6", "#2171B5", "#084594"))(256); maximum <- max(d$Prioritized_genes)
    for (i in seq_along(tissues)) for (j in seq_along(ids)) {
      r <- d[d$Tissue == tissues[i] & d$DGWAS_ID == ids[j], ]; if (nrow(r) != 1L) stop("Missing tissue/trait cell.")
      yy <- 11 - i; fill <- palette[1 + round(r$Prioritized_genes / maximum * 255)]; rect(j-.5, yy-.5, j+.5, yy+.5, col = fill, border = "white")
      text(j, yy, r$Prioritized_genes, col = if (r$Prioritized_genes > maximum*.55) "white" else "black", font = 2)
    }
    axis(2, at = 10:1, labels = tissues, las = 2, tick = FALSE, cex.axis = .75)
    axis(1, at = 1:3, labels = c("Depression", "Sleep disorders", "Anxiety disorders"), tick = FALSE, cex.axis = .8)
    for (j in seq_along(ids)) {t <- unique(d$Trait_total_n[d$DGWAS_ID == ids[j]]); if (length(t) != 1L) stop("Ambiguous trait total."); text(j, 10.6, paste0("n=", t), xpd = NA, font = 2)}
  }
  p <- file.path(ensure_output_dir(paths), "Figure5e_original_reported_values.pdf"); if (file.exists(p)) stop("Output already exists: ", p, call. = FALSE)
  pdf(p, width = 10, height = 7, useDingbats = FALSE); on.exit(dev.off(), add = TRUE); draw(); message("Wrote ", p); invisible(d)
}
if (sys.nframe() == 0L) plot_original_figure5e()
