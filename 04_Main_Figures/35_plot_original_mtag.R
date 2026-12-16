# Original-style Manhattan pair for each historical output that is available.
# This visualises historical MTAG results; it does not rerun or validate MTAG.
source("02_Data_Processing/00_config.R")
source("04_Main_Figures/32_historical_mtag_summary.R")
plot_one_historical_mtag <- function(path, trait_id, destination) {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table.", call. = FALSE)
  s <- summarise_historical_mtag(path, trait_id, recover_zero_p = FALSE)
  d <- data.table::fread(path, select = c("snpid", "chr", "bpos", "z", "mtag_z", "mtag_pval"), showProgress = FALSE)
  d <- d[chr %in% 1:22 & is.finite(bpos) & bpos > 0 & is.finite(z) & is.finite(mtag_z) & is.finite(mtag_pval) & mtag_pval > 0 & mtag_pval <= 1]
  d[, gwas_p := 2 * pnorm(-abs(z))]
  chr <- d[, .(last = max(bpos)), by = chr][order(chr)]; chr[, offset := data.table::shift(cumsum(as.numeric(last)), fill = 0)]
  d <- merge(d, chr[, .(chr, offset)], by = "chr", sort = FALSE); d[, pos := offset + bpos]
  col <- switch(trait_id, `DGWAS-5560` = c("#B2C7E9", "#28509B"), `DGWAS-4096` = c("#EEBDBF", "#913333"), `DGWAS-7100` = c("#B4D8A7", "#2E782F"), c("grey75", "grey35"))
  if (file.exists(destination)) stop("Output already exists: ", destination, call. = FALSE)
  png(destination, width = 3000, height = 1500, res = 250, type = "cairo"); on.exit(dev.off(), add = TRUE)
  par(mfrow = c(1, 2), mar = c(5.2, 4, 3, 1), mgp = c(2.2, .5, 0), tcl = -.2)
  for (j in 1:2) {
    values <- if (j == 1) d$gwas_p else d$mtag_pval; y <- -log10(values); ymax <- max(15, ceiling(max(y, na.rm = TRUE)))
    plot(NA, xlim = c(0, max(d$pos)), ylim = c(0, ymax), xaxt = "n", xlab = "", ylab = expression(-log[10](P)), main = paste(trait_id, if (j == 1) "GWAS" else "MTAG"))
    points(d$pos, y, pch = 16, cex = .18, col = col[1 + d$chr %% 2]); abline(h = -log10(5e-8), lty = 2, col = "grey35"); abline(h = 5, lty = 3, col = "grey50")
    mids <- chr$offset + chr$last / 2; axis(1, at = mids, labels = FALSE)
    yr <- par("usr"); ylab <- yr[3] - (yr[4] - yr[3]) * ifelse(chr$chr >= 16 & chr$chr %% 2 == 0, .085, .035)
    text(mids, ylab, labels = chr$chr, srt = 90, cex = .65, xpd = NA); mtext("Chromosome", side = 1, line = 4)
    lead <- if (j == 1) s$gwas_leads else s$mtag_leads; m <- match(lead$snpid, d$snpid)
    points(d$pos[m], y[m], pch = 4, cex = .6, col = "#D97900", lwd = 1)
    meanchi <- if (j == 1) s$summary$gwas_mean_chi2 else s$summary$mtag_mean_chi2
    mtext(sprintf("Mean chi-squared = %.2f; 500-kb leads = %d", meanchi, length(m)), 3, line = .25, cex = .75)
  }
  invisible(s$summary)
}
if (sys.nframe() == 0L) {
  paths <- read_study_config(); out <- ensure_output_dir(paths)
  for (id in names(paths$original_mtag)) {
    f <- paths$original_mtag[[id]]
    if (!nzchar(f) || !file.exists(f)) { message("MISSING historical MTAG output: ", id); next }
    dest <- file.path(out, paste0("Figure5_original_", id, ".png")); plot_one_historical_mtag(f, id, dest); message("Wrote ", dest)
  }
}
