# Recalculate the original figure's 500-kb lead counts from historical MTAG output.
# Default reproduces the original p > 0 filter; optional recovery derives P from Z.
lead_snps_500kb <- function(dat, p_column, window_bp = 500000, threshold = 5e-8) {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table.", call. = FALSE)
  if (!all(c("snpid", "chr", "bpos", p_column) %in% names(dat))) stop("Missing required columns.", call. = FALSE)
  d <- data.table::as.data.table(dat)[is.finite(get(p_column)) & get(p_column) > 0 & get(p_column) <= threshold]
  data.table::setorderv(d, p_column); keep <- vector("list", 0L)
  while (nrow(d)) {
    top <- d[1L]; keep[[length(keep) + 1L]] <- top
    d <- d[!(chr == top$chr & abs(bpos - top$bpos) <= window_bp)]
  }
  if (length(keep)) data.table::rbindlist(keep) else d
}
summarise_historical_mtag <- function(path, trait_id, recover_zero_p = FALSE) {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table.", call. = FALSE)
  if (!file.exists(path)) stop("Historical MTAG file not found: ", path, call. = FALSE)
  d <- data.table::fread(path, select = c("snpid", "chr", "bpos", "z", "mtag_z", "mtag_pval"), showProgress = FALSE)
  if (anyDuplicated(d$snpid)) stop("Duplicate SNP IDs; source requires review.", call. = FALSE)
  d <- d[chr %in% 1:22 & is.finite(bpos) & bpos > 0 & is.finite(z) & is.finite(mtag_z) & is.finite(mtag_pval) & mtag_pval >= 0 & mtag_pval <= 1]
  zero_count <- sum(d$mtag_pval == 0)
  if (recover_zero_p) d[mtag_pval == 0, mtag_pval := 2 * pnorm(-abs(mtag_z))]
  d <- d[mtag_pval > 0]; d[, gwas_p := 2 * pnorm(-abs(z))]
  gwas <- lead_snps_500kb(d, "gwas_p"); mtag <- lead_snps_500kb(d, "mtag_pval")
  list(summary = data.frame(trait_id = trait_id, SNPs = nrow(d), gwas_mean_chi2 = mean(d$z^2), mtag_mean_chi2 = mean(d$mtag_z^2), gwas_significant = sum(d$gwas_p <= 5e-8), mtag_significant = sum(d$mtag_pval <= 5e-8), gwas_leads_500kb = nrow(gwas), mtag_leads_500kb = nrow(mtag), originally_zero_p = zero_count, recovered_zero_p = recover_zero_p), gwas_leads = gwas, mtag_leads = mtag)
}
if (sys.nframe() == 0L) {
  source("02_Data_Processing/00_config.R"); paths <- read_study_config(); recover <- "--recover-zero-p" %in% commandArgs(trailingOnly = TRUE)
  out <- ensure_output_dir(paths); target <- file.path(out, if (recover) "historical_mtag_summary_zero_p_recovered.csv" else "historical_mtag_summary_as_plotted.csv")
  if (file.exists(target)) stop("Output already exists: ", target, call. = FALSE)
  results <- list()
  for (id in names(paths$original_mtag)) {
    f <- paths$original_mtag[[id]]
    if (!nzchar(f) || !file.exists(f)) { message("MISSING historical MTAG output: ", id); next }
    results[[id]] <- summarise_historical_mtag(f, id, recover)$summary
  }
  if (!length(results)) stop("No historical MTAG files are configured.", call. = FALSE)
  write.csv(do.call(rbind, results), target, row.names = FALSE); message("Wrote ", target)
}
