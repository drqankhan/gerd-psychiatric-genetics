# Recover conditional linear MTAG-Z weights from historical locus-level output.
# This is a forensic check; locus-limited fit does not recover the complete
# historical MTAG output, its covariance matrices, sample-overlap assumptions,
# genome-wide SNP-selection rules, or demonstrate independent causal evidence.
source("02_Data_Processing/00_config.R")
# Locus-level summary statistics remain local; they are not bundled.
# Prefer the author's original file, with an optional locally held combined table.
read_original_mtag_locus <- function(paths, id) {
  if (!id %in% c("DGWAS-5560", "DGWAS-4096", "DGWAS-7100")) stop("Invalid dataset ID.", call. = FALSE)
  f <- file.path(paths$original_coloc_root, id, "locus1_sumstats.txt")
  if (file.exists(f)) return(data.table::fread(f, showProgress = FALSE))
  if (!file.exists("01_Source_Data/Reported_results/figure5_original_locus_snps.csv")) stop("Missing local historical locus summary data: ", id, "; set original_coloc_root to the author-supplied files.", call. = FALSE)
  all <- data.table::fread("01_Source_Data/Reported_results/figure5_original_locus_snps.csv", showProgress = FALSE)
  d <- all[dataset_id == id]; d[, dataset_id := NULL]
  if (!nrow(d)) stop("Missing bundled historical locus data: ", id, call. = FALSE)
  d
}
recover_original_mtag_weights <- function(paths = read_study_config(),
  historical_gerd = file.path(paths$article_root, "New reconstruction of the article/data/downloads/gwas/GERD_MTAG_HISTORICAL_GCST90000514/GCST90000514_buildGRCh37.tsv.gz"),
  expected_md5 = "8a6ea7881ba43e18adddb5c770b9a012", tolerance = 1e-10,
  output_dir = file.path(ensure_output_dir(paths), "original_mtag_weight_audit")) {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table.", call. = FALSE)
  if (!file.exists(historical_gerd)) stop("Historical MTAG-derived GERD release is missing.", call. = FALSE)
  md5 <- unname(tools::md5sum(historical_gerd))
  if (!identical(tolower(md5), tolower(expected_md5))) stop("Historical GERD release does not match the recorded MD5; inspect provenance.", call. = FALSE)
  ids <- c("DGWAS-5560", "DGWAS-4096", "DGWAS-7100")
  fields <- c("variant_id", "chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error")
  g <- data.table::fread(historical_gerd, select = fields, showProgress = FALSE)
  data.table::setnames(g, fields[1:5], c("snpid", "source_chr", "source_bp", "source_a1", "source_a2"))
  if (anyDuplicated(g$snpid)) stop("Historical GERD release contains duplicate SNP IDs.", call. = FALSE)
  complement <- function(x) chartr("ACGT", "TGCA", x)
  align <- function(a, b, x, y) ifelse((a == x & b == y) | (a == complement(x) & b == complement(y)), 1L,
      ifelse((a == y & b == x) | (a == complement(y) & b == complement(x)), -1L, NA_integer_))
  results <- lapply(ids, function(id) {
    d <- read_original_mtag_locus(paths, id)
    if (!all(c("snpid", "chr", "bpos", "a1", "a2", "z", "n", "freq", "mtag_se", "mtag_z") %in% names(d)) || anyDuplicated(d$snpid)) stop("Invalid locus data: ", id, call. = FALSE)
    m <- merge(d, g, by = "snpid")
    m <- m[chr == source_chr & bpos == source_bp & is.finite(standard_error) & standard_error > 0]
    pal <- (m$a1 == "A" & m$a2 == "T") | (m$a1 == "T" & m$a2 == "A") | (m$a1 == "C" & m$a2 == "G") | (m$a1 == "G" & m$a2 == "C")
    m <- m[!pal]; s <- align(m$a1, m$a2, m$source_a1, m$source_a2); ok <- !is.na(s); m <- m[ok]; s <- s[ok]
    zg <- s * m$beta / m$standard_error; ok <- is.finite(zg) & is.finite(m$z) & is.finite(m$mtag_z); m <- m[ok]; zg <- zg[ok]
    if (nrow(m) < 20L || length(unique(m$n)) != 1L) stop("Insufficient compatible locus SNPs or variable N for ", id, call. = FALSE)
    # Deterministic SNP split checks the algebra on held-out rows. Linked SNPs in
    # one locus are not independent validation of a genome-wide model.
    data.table::setorder(m, snpid)
    # Recompute alignment after sorting so that z and GERD statistics stay paired.
    sg <- align(m$a1, m$a2, m$source_a1, m$source_a2); x <- cbind(GERD = sg * m$beta / m$standard_error, psychiatric = m$z)
    train <- seq_len(nrow(m)) %% 2L == 1L; holdout <- !train
    fit <- stats::lm.fit(x[train, , drop = FALSE], m$mtag_z[train]); predicted <- as.vector(x[holdout, , drop = FALSE] %*% fit$coefficients)
    if (anyNA(fit$coefficients) || max(abs(predicted - m$mtag_z[holdout])) > tolerance) stop("Historical locus Z weights do not validate for ", id, call. = FALSE)
    allfit <- stats::lm.fit(x, m$mtag_z)
    se_ok <- is.finite(m$freq) & m$freq > 0 & m$freq < 1 & is.finite(m$mtag_se) & m$mtag_se > 0
    if (sum(se_ok) != nrow(m)) stop("Invalid historical frequency/SE for ", id, call. = FALSE)
    std_se <- m$mtag_se * sqrt(2 * m$freq * (1 - m$freq))
    if ((max(std_se) - min(std_se)) / median(std_se) > tolerance) stop("Nonconstant standardised MTAG SE for ", id, call. = FALSE)
    data.frame(dataset_id = id, original_locus_rows = nrow(d), matched_unambiguous = nrow(m), train_rows = sum(train), holdout_rows = sum(holdout), psychiatric_N_recorded = unique(m$n), GERD_weight = allfit$coefficients[1], psychiatric_weight = allfit$coefficients[2], standardised_mtag_se = median(std_se), max_holdout_absolute_Z_error = max(abs(predicted - m$mtag_z[holdout])), locus_chromosomes = paste(sort(unique(m$chr)), collapse = ";"), GERD_file_md5 = md5, row.names = NULL)
  })
  results <- do.call(rbind, results)
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    target <- file.path(output_dir, "historical_locus_mtag_weight_checks.csv")
    if (file.exists(target)) stop("Output already exists; choose an empty output directory.", call. = FALSE)
    write.csv(results, target, row.names = FALSE); message("Wrote ", target)
  }
  results
}
if (sys.nframe() == 0L) print(recover_original_mtag_weights(), row.names = FALSE)
