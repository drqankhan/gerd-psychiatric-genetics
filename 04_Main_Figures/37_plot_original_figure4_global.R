# Original Figure 4 selected global rg and observed h2. Local loci are not included.
source("02_Data_Processing/00_config.R")
plot_original_global_genetics <- function(paths = read_study_config()) {
  g <- read.csv("01_Source_Data/Reported_results/figure4_original_global.csv", check.names = FALSE, stringsAsFactors = FALSE)
  h <- read.csv("01_Source_Data/Reported_results/figure4_original_heritability.csv", check.names = FALSE, stringsAsFactors = FALSE)
  ids <- c("DGWAS-4100", "DGWAS-5561", "DGWAS-5560", "DGWAS-72", "DGWAS-369", "DGWAS-2591", "DGWAS-4096", "DGWAS-546", "DGWAS-79", "DGWAS-1587")
  labels <- c("SMK", "MDD", "DEP-B", "DEP/DYS", "ANX", "MOOD", "SLE", "SUD", "AMD", "SOM")
  g <- g[match(ids, g[["Trait ID"]]), ]; h <- h[match(c(ids, "GERD"), h[["Trait ID"]]), ]
  if (nrow(g) != 10L || nrow(h) != 11L || anyNA(g[["Trait ID"]]) || anyNA(h[["Trait ID"]])) stop("Missing selected genetic values.", call. = FALSE)
  rg <- g[["Global genetic correlation (rg)"]]; h2 <- h[["Observed SNP-based heritability"]]
  if (any(!is.finite(rg)) || any(!is.finite(h2))) stop("Non-finite genetic values.", call. = FALSE)
  p <- file.path(ensure_output_dir(paths), "Figure4_original_global_heritability.pdf"); if (file.exists(p)) stop("Output already exists: ", p, call. = FALSE)
  pdf(p, width = 13, height = 5, useDingbats = FALSE); on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(6, 4, 3, 1), mgp = c(2.3, .65, 0), tcl = -.2)
  barplot(rg, names.arg = labels, col = "#E64B35", las = 2, ylim = c(0, max(.8, rg*1.15)), ylab = "Global genetic correlation", main = "Original reported rg", cex.names = .75)
  mid <- barplot(h2, names.arg = c(labels, "GERD"), col = c(rep("#2C7FB8", 10), "#F4A337"), las = 2, ylim = c(0, max(.08, h2*1.15)), ylab = "Observed SNP-based heritability", main = "Original reported heritability", cex.names = .75)
  text(mid, h2, sprintf("%.3f", h2), pos = 3, cex = .7)
  message("Wrote ", p, "; Figure 4 local region panel is not regenerated here.")
  invisible(list(global_rg = g, h2 = h))
}
if (sys.nframe() == 0L) plot_original_global_genetics()
