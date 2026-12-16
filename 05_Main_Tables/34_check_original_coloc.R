# Validate the three saved original coloc summaries and SNP-level posterior tables.
# This reads previous outputs; it does not refit coloc or establish causal sharing.
source("02_Data_Processing/00_config.R")
check_original_coloc <- function(paths = read_study_config()) {
  ids <- c("DGWAS-5560", "DGWAS-4096", "DGWAS-7100"); expected_marker <- c("rs12062845", "rs773108", "rs4421623")
  results <- lapply(seq_along(ids), function(i) {
    folder <- file.path(paths$original_coloc_root, ids[i]); sp <- file.path(folder, "coloc_snp.csv"); rp <- file.path(folder, "coloc_result.csv")
    if (!file.exists(sp) || !file.exists(rp)) stop("Missing original coloc outputs for ", ids[i], call. = FALSE)
    snps <- read.csv(sp, check.names = FALSE, stringsAsFactors = FALSE); summary <- read.csv(rp, check.names = FALSE, stringsAsFactors = FALSE)
    if (nrow(summary) != 1L || !all(c("nsnps", "PP.H4.abf") %in% names(summary)) || !all(c("snp", "SNP.PP.H4") %in% names(snps))) stop("Unexpected coloc columns for ", ids[i], call. = FALSE)
    if (anyDuplicated(snps$snp) || nrow(snps) != as.integer(summary$nsnps) || sum(snps$snp == expected_marker[i]) != 1L || abs(sum(snps$SNP.PP.H4) - 1) > 1e-6) stop("Original coloc output mismatch for ", ids[i], call. = FALSE)
    data.frame(dataset_id = ids[i], historical_marker = expected_marker[i], matched_snps = nrow(snps), PP_H4 = as.numeric(summary$PP.H4.abf))
  })
  do.call(rbind, results)
}
if (sys.nframe() == 0L) {paths <- read_study_config(); result <- check_original_coloc(paths); p <- file.path(ensure_output_dir(paths), "original_coloc_summary.csv"); if (file.exists(p)) stop("Output already exists: ", p, call. = FALSE); write.csv(result, p, row.names = FALSE); print(result, row.names = FALSE)}
