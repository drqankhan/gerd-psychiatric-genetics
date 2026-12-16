# Compare historical reverse-MR SNP lists with a few evidence-based selection
# candidates. This does not discover the historical driver or validate outcome-
# dependent filters; the reported lists are used as comparison targets.
source("02_Data_Processing/00_config.R")
audit_reverse_selection <- function(paths = read_study_config(),
  input_dir = "01_Source_Data/Local_restricted/mr_figure3",
  output_dir = file.path(ensure_output_dir(paths), "reverse_selection_audit")) {
  if (!requireNamespace("TwoSampleMR", quietly = TRUE)) stop("Install TwoSampleMR.", call. = FALSE)
  loo <- read.csv("01_Source_Data/Reported_results/figure3a_original_leave_one_out.csv", stringsAsFactors = FALSE)
  refs <- loo[loo$direction == "Reverse", c("pair_id", "SNP"), drop = FALSE]
  if (anyDuplicated(refs) || length(unique(refs$pair_id)) != 9L) stop("Invalid archived reference sets.", call. = FALSE)
  outcome_file <- file.path(input_dir, "GERD_historical_MTAG_union_outcome.csv")
  if (!file.exists(outcome_file)) stop("Missing historical GERD outcome extract: ", outcome_file, call. = FALSE)
  y <- read.csv(outcome_file, check.names = FALSE, stringsAsFactors = FALSE)
  y$eaf.outcome <- as.numeric(y$eaf.outcome)
  y$mr_keep.outcome <- is.finite(y$beta.outcome) & is.finite(y$se.outcome) & y$se.outcome > 0 & is.finite(y$pval.outcome) & y$pval.outcome >= 0 & y$pval.outcome <= 1
  results <- list(); variants <- list(); harmonised <- list()
  for (id in unique(refs$pair_id)) {
    # The recovered 6163 pre-clumped file uses a relaxed P threshold of 5e-6;
    # the other eight files are marked 5e-8. These are source filenames, not a
    # claim that full original GWAS-to-instrument clumping was reproduced.
    suffix <- if (id == "DGWAS-6163") "_5e6_clump_format.csv" else "_5e8_clump_format.csv"
    f <- file.path(input_dir, "reverse", paste0(id, suffix))
    if (!file.exists(f)) stop("Missing reverse source instruments: ", id, call. = FALSE)
    x <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
    x <- x[, nzchar(names(x)), drop = FALSE]
    needed <- c("SNP", "beta.exposure", "eaf.exposure", "samplesize.exposure")
    if (!all(needed %in% names(x)) || anyDuplicated(x$SNP)) stop("Invalid source instruments: ", id, call. = FALSE)
    source_n <- nrow(x)
    # Mirrors the archived legacy MR code for provenance, without endorsing
    # the approximate R2/F expression as a sound instrument-strength metric.
    x$legacy_R2 <- 2 * x$eaf.exposure * (1 - x$eaf.exposure) * x$beta.exposure^2
    x$legacy_F <- x$legacy_R2 / (1 - x$legacy_R2) * (x$samplesize.exposure[1] - 2)
    if (!is.na(x$eaf.exposure[1]) && !is.na(x$samplesize.exposure[1]) && x$samplesize.exposure[1] > 0) {
      x <- x[!is.na(x$legacy_F) & x$legacy_F > 10, , drop = FALSE]
    }
    x$mr_keep.exposure <- TRUE
    d <- suppressMessages(TwoSampleMR::harmonise_data(x, y, action = 2))
    if (anyDuplicated(d$SNP)) stop("Duplicate harmonised SNPs: ", id, call. = FALSE)
    keep <- !is.na(d$mr_keep) & d$mr_keep
    # Candidate 1: harmonisation only. Candidate 2 is in archived code 043_helan_buchong.R.
    # Candidate 3 is the rule inferred for the forward original figure series.
    has_p <- !is.na(d$pval.outcome)
    p01 <- keep & has_p & d$pval.outcome >= 1e-2
    forward_rule <- keep & !is.na(d$palindromic) & !d$palindromic & has_p & d$pval.outcome >= 1e-5
    wanted <- refs$SNP[refs$pair_id == id]
    record <- function(label, selected) {
      actual <- d$SNP[selected]
      data.frame(pair_id = id, candidate = label, source_snps = source_n,
        after_legacy_strength = nrow(x), harmonised_rows = nrow(d),
        reported_snps = length(wanted), candidate_snps = length(actual),
        reported_missing_from_candidate = length(setdiff(wanted, actual)),
        extra_candidate_snps = length(setdiff(actual, wanted)),
        exact_set_match = setequal(wanted, actual), stringsAsFactors = FALSE)
    }
    results[[id]] <- rbind(record("harmonised_only", keep),
      record("archived_outcome_p_ge_0.01", p01),
      record("inferred_forward_rule", forward_rule))
    harmonised[[id]] <- d
    variants[[id]] <- data.frame(pair_id = id, SNP = d$SNP,
      archived_selected = d$SNP %in% wanted, harmonised_keep = keep,
      candidate_archived_p_ge_0.01 = p01, candidate_forward_rule = forward_rule,
      stringsAsFactors = FALSE)
  }
  results <- do.call(rbind, results); variants <- do.call(rbind, variants)
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    targets <- file.path(output_dir, c("reverse_selection_summary.csv", "reverse_selection_variant_flags.csv"))
    if (any(file.exists(targets))) stop("Output already exists; choose an empty output directory.", call. = FALSE)
    write.csv(results, targets[1], row.names = FALSE); write.csv(variants, targets[2], row.names = FALSE)
  }
  message("Selection candidates audited. Matching a set does not establish historical provenance or causal validity.")
  invisible(list(summary = results, variants = variants, harmonised = harmonised))
}
if (sys.nframe() == 0L) print(audit_reverse_selection()$summary, row.names = FALSE)
