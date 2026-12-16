# Reconstruct historical MTAG output from recovered locus weights and source GWAS.
# This is an INFERRED reconstruction, not recovered original full files. SNP set,
# effective N and covariance settings must still be independently confirmed.
source("02_Data_Processing/00_config.R")
source("09_Documentation/Prior_audits/12_recover_original_mtag_weights.R")
source("09_Documentation/Prior_audits/13_validate_historical_mtag_sources.R")
source("04_Main_Figures/32_historical_mtag_summary.R")
reconstruct_original_mtag <- function(paths = read_study_config(), ids = c("DGWAS-5560", "DGWAS-4096", "DGWAS-7100"),
  source_files = NULL,
  historical_gerd = file.path(paths$article_root, "New reconstruction of the article/data/downloads/gwas/GERD_MTAG_HISTORICAL_GCST90000514/GCST90000514_buildGRCh37.tsv.gz"),
  hm3_file = file.path(paths$article_root, "New reconstruction of the article/tools/MTAG/ld_ref_panel/eur_w_ld_chr/w_hm3.snplist"),
  output_dir = file.path(ensure_output_dir(paths), "inferred_original_mtag"), verify_hashes = TRUE) {
  if (!requireNamespace("data.table", quietly = TRUE) || !requireNamespace("digest", quietly = TRUE)) stop("Install data.table and digest.", call. = FALSE)
  all_ids <- c("DGWAS-5560", "DGWAS-4096", "DGWAS-7100")
  if (!length(ids) || anyDuplicated(ids) || !all(ids %in% all_ids)) stop("Invalid dataset IDs.", call. = FALSE)
  base <- file.path(paths$article_root, "New reconstruction of the article/data/downloads/gwas")
  if (is.null(source_files)) source_files <- c(`DGWAS-5560` = file.path(base, "DGWAS-5560/DGWAS-5560.gz"), `DGWAS-4096` = file.path(base, "DGWAS-4096/finngen_R9_SLEEP.gz"), `DGWAS-7100` = file.path(base, "DGWAS-7100/DGWAS-7100.gz"))
  if (!all(ids %in% names(source_files)) || !all(file.exists(source_files[ids])) || !file.exists(hm3_file) || !file.exists(historical_gerd)) stop("Historical inputs or reference are missing.", call. = FALSE)
  if (!is.logical(verify_hashes) || length(verify_hashes) != 1L || is.na(verify_hashes)) stop("verify_hashes must be TRUE or FALSE.", call. = FALSE)
  sha <- function(f) digest::digest(file = f, algo = "sha256")
  expected_source <- c(`DGWAS-5560` = "439f53f2892d5aee0fd534ddb6a728de1458dcb7cd80cbbe5734b569214160af", `DGWAS-4096` = "525c4ed99c735ebb5316a5c509fac13bf16115da5d05b7bfac15104326b896dc", `DGWAS-7100` = "1426dff700d1dd9451a6c90c49a37439c93c63794c4e533fc0ba618881ce389d")
  if (verify_hashes) {
    if (sha(hm3_file) != "ec73fca0b696e8beba465b51e52911676fcade375bcc9475d99c0ec30509d3ed") stop("HM3 reference SHA-256 mismatch.", call. = FALSE)
    for (id in ids) if (sha(source_files[[id]]) != expected_source[[id]]) stop("Psychiatric source SHA-256 mismatch: ", id, call. = FALSE)
  }
  weights <- recover_original_mtag_weights(paths, historical_gerd = historical_gerd, output_dir = NULL)
  fields <- c("variant_id", "chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error")
  g <- data.table::fread(historical_gerd, select = fields, showProgress = FALSE)
  data.table::setnames(g, fields, c("snpid", "chr", "bpos", "a1", "a2", "gerd_beta", "gerd_se"))
  hm <- data.table::fread(hm3_file, select = "SNP", showProgress = FALSE)
  if (anyDuplicated(g$snpid) || anyDuplicated(hm$SNP)) stop("Duplicate IDs in GERD or HM3 reference.", call. = FALSE)
  g <- g[snpid %in% hm$SNP]; if (!nrow(g)) stop("No GERD/HM3 overlap.", call. = FALSE)
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  targets <- file.path(output_dir, c(paste0(ids, "_INFERRED_historical_mtag.tsv.gz"), "reconstruction_summary.csv"))
  if (any(file.exists(targets))) stop("Output already exists; choose an empty output directory.", call. = FALSE)
  complement <- function(x) chartr("ACGT", "TGCA", x)
  summaries <- list(); refs <- read.csv("01_Source_Data/Reported_results/figure5abc_original_metrics.csv", stringsAsFactors = FALSE)
  for (id in ids) {
    message("Streaming source file for ", id, "; this can take several minutes.")
    is_finngen <- id == "DGWAS-4096"
    psy <- read_matching_summary_rows(source_files[[id]], g$snpid, if (is_finngen) 5L else 1L, if (is_finngen) "\t" else ",")
    if (is_finngen) {
      required <- c("rsids", "alt", "ref", "beta", "sebeta", "af_alt")
      if (!all(required %in% names(psy))) stop("Unexpected FinnGen source columns.", call. = FALSE)
      data.table::setnames(psy, required, c("snpid", "psy_a1", "psy_a2", "psy_beta", "psy_se", "psy_freq"))
    } else {
      required <- c("SNP", "effect_allele", "other_allele", "beta", "se", "eaf", "samplesize")
      if (!all(required %in% names(psy))) stop("Unexpected psychiatric source columns: ", id, call. = FALSE)
      expected_n <- weights$psychiatric_N_recorded[match(id, weights$dataset_id)]
      if (any(!is.finite(psy$samplesize) | psy$samplesize != expected_n)) stop("Source N differs from archived locus N: ", id, call. = FALSE)
      data.table::setnames(psy, required[1:6], c("snpid", "psy_a1", "psy_a2", "psy_beta", "psy_se", "psy_freq"))
    }
    psy <- psy[, .(snpid, psy_a1, psy_a2, psy_beta, psy_se, psy_freq)]
    raw_n <- nrow(psy); m <- merge(psy, g, by = "snpid", allow.cartesian = TRUE)
    sign <- ifelse(m$a1 == m$psy_a1 & m$a2 == m$psy_a2, 1L,
      ifelse(m$a1 == m$psy_a2 & m$a2 == m$psy_a1, -1L,
      ifelse(m$a1 == complement(m$psy_a1) & m$a2 == complement(m$psy_a2), 1L,
      ifelse(m$a1 == complement(m$psy_a2) & m$a2 == complement(m$psy_a1), -1L, NA_integer_))))
    m[, sign_align := sign]; bad_alleles <- sum(is.na(sign)); m <- m[!is.na(sign_align)]
    duplicates <- m[duplicated(snpid) | duplicated(snpid, fromLast = TRUE), unique(snpid)]
    m <- m[!snpid %in% duplicates]
    valid <- is.finite(m$psy_beta) & is.finite(m$psy_se) & m$psy_se > 0 & is.finite(m$psy_freq) & m$psy_freq > 0 & m$psy_freq < 1 & is.finite(m$gerd_beta) & is.finite(m$gerd_se) & m$gerd_se > 0 & m$chr %in% 1:22 & is.finite(m$bpos) & m$bpos > 0
    invalid_n <- sum(!valid); m <- m[valid]; wt <- weights[weights$dataset_id == id, , drop = FALSE]
    m[, `:=`(gerd_z = gerd_beta / gerd_se, z = sign_align * psy_beta / psy_se)]
    m[, `:=`(mtag_z = wt$GERD_weight * gerd_z + wt$psychiatric_weight * z, mtag_se = wt$standardised_mtag_se / sqrt(2 * psy_freq * (1 - psy_freq)))]
    # Reproduce historical numeric P behaviour, including printed zeros. The
    # stable P column is retained separately for sensitivity/diagnostic use.
    m[, `:=`(mtag_beta = mtag_z * mtag_se, mtag_pval = 2 * (1 - pnorm(abs(mtag_z))), mtag_pval_stable = 2 * pnorm(-abs(mtag_z)), gwas_pval = 2 * pnorm(-abs(z)))]
    locus <- read_original_mtag_locus(paths, id)
    check <- merge(locus, m, by = c("snpid", "chr", "bpos"), suffixes = c("_reported", "_inferred"))
    if (nrow(check) != nrow(locus) || any(check$a1_reported != check$a1_inferred) || any(check$a2_reported != check$a2_inferred)) stop("Inferred set does not include all archived locus SNPs in matching orientation: ", id, call. = FALSE)
    max_z <- max(abs(check$mtag_z_reported - check$mtag_z_inferred)); max_b <- max(abs(check$mtag_beta_reported - check$mtag_beta_inferred)); max_se <- max(abs(check$mtag_se_reported - check$mtag_se_inferred))
    if (max_z > 1e-10 || max_b > 1e-10 || max_se > 1e-10) stop("Archived locus MTAG validation failed: ", id, call. = FALSE)
    plotted <- m[mtag_pval > 0 & mtag_pval <= 1]; gw <- lead_snps_500kb(plotted, "gwas_pval"); mt <- lead_snps_500kb(plotted, "mtag_pval")
    ref <- refs[refs$dataset_id == id, , drop = FALSE]; if (nrow(ref) != 1L) stop("Missing reported figure metrics.", call. = FALSE)
    r <- data.frame(dataset_id = id, source_rows_matching_hm3_gerd = raw_n, allele_incompatible_rows = bad_alleles, ambiguous_duplicate_SNPs_excluded = length(duplicates), invalid_rows_excluded = invalid_n, inferred_variants = nrow(m), plotted_variants = nrow(plotted), original_zero_P_excluded = sum(m$mtag_pval == 0), inferred_GWAS_leads = nrow(gw), reported_GWAS_leads = ref$gwas_leads_500kb, inferred_MTAG_leads = nrow(mt), reported_MTAG_leads = ref$mtag_leads_500kb, inferred_GWAS_mean_chi2 = mean(plotted$z^2), reported_GWAS_mean_chi2 = ref$gwas_mean_chi2_rounded, inferred_MTAG_mean_chi2 = mean(plotted$mtag_z^2), reported_MTAG_mean_chi2 = ref$mtag_mean_chi2_rounded, historical_locus_SNPs_validated = nrow(check), max_locus_Z_error = max_z, max_locus_beta_error = max_b, max_locus_SE_error = max_se, source_sha256 = if (verify_hashes) expected_source[[id]] else "not verified")
    if (r$inferred_GWAS_leads != r$reported_GWAS_leads || r$inferred_MTAG_leads != r$reported_MTAG_leads || abs(r$inferred_GWAS_mean_chi2 - r$reported_GWAS_mean_chi2) > .0051 || abs(r$inferred_MTAG_mean_chi2 - r$reported_MTAG_mean_chi2) > .0051) stop("Reconstructed aggregate figure metrics do not match reported metrics: ", id, call. = FALSE)
    m[, `:=`(n = wt$psychiatric_N_recorded, freq = psy_freq, eaf_aligned_to_a1 = ifelse(sign_align == 1L, psy_freq, 1 - psy_freq), frequency_note = ifelse(sign_align == 1L, "source_frequency_same_as_a1", "source_frequency_opposite_to_a1"))]
    result <- m[, .(snpid, chr, bpos, a1, a2, z, n, freq, eaf_aligned_to_a1, frequency_note, mtag_beta, mtag_se, mtag_z, mtag_pval, mtag_pval_stable)]
    dest <- file.path(output_dir, paste0(id, "_INFERRED_historical_mtag.tsv.gz")); data.table::fwrite(result, dest, sep = "\t")
    summaries[[id]] <- r; print(r); rm(psy, m, plotted, result, check); gc()
  }
  result_summary <- do.call(rbind, summaries); write.csv(result_summary, file.path(output_dir, "reconstruction_summary.csv"), row.names = FALSE)
  message("Inferred reconstruction completed. Original full sleep/anxiety files and historical covariance matrices are not recovered.")
  invisible(result_summary)
}
if (sys.nframe() == 0L) print(reconstruct_original_mtag(), row.names = FALSE)
