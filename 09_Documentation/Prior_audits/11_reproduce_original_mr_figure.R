# Refit Figure 3a IVW and leave-one-out rows using independently selected SNPs.
# The forward rule is inferred by comparing the result sets; the reverse rule is
# documented in an archived MR library. Upstream clumping and the exact driver
# are not established. Outcome-based filters can bias MR estimates.
source("02_Data_Processing/00_config.R")
source("09_Documentation/Prior_audits/15_audit_reverse_selection.R")
reproduce_original_figure3a <- function(paths = read_study_config(),
                                        forward_dir = "01_Source_Data/Local_restricted/mr_figure3/forward",
                                        reverse_input_dir = "01_Source_Data/Local_restricted/mr_figure3",
                                        output_dir = file.path(ensure_output_dir(paths), "figure3a_historical_refit"),
                                        tolerance = 1e-10) {
  if (!requireNamespace("TwoSampleMR", quietly = TRUE)) stop("Install TwoSampleMR.", call. = FALSE)
  if (!is.numeric(tolerance) || length(tolerance) != 1L || !is.finite(tolerance) || tolerance <= 0) stop("Invalid tolerance.", call. = FALSE)
  ref <- read.csv("01_Source_Data/Reported_results/figure3a_original.csv", stringsAsFactors = FALSE)
  loo <- read.csv("01_Source_Data/Reported_results/figure3a_original_leave_one_out.csv", stringsAsFactors = FALSE)
  needed_ref <- c("pair_id", "direction", "nsnp", "b", "se", "pval")
  needed_loo <- c("pair_id", "direction", "SNP", "b", "se")
  if (nrow(ref) != 18L || nrow(loo) != 584L || !all(needed_ref %in% names(ref)) || !all(needed_loo %in% names(loo)) || anyDuplicated(ref[c("pair_id", "direction")]) || anyDuplicated(loo[c("pair_id", "direction", "SNP")])) stop("Invalid reported figure/leave-one-out tables.", call. = FALSE)
  reverse_audit <- audit_reverse_selection(paths = paths, input_dir = reverse_input_dir, output_dir = NULL)
  fits <- list(); omissions <- list()
  for (i in seq_len(nrow(ref))) {
    row <- ref[i, ]; id <- row$pair_id; direction <- row$direction
    if (!direction %in% c("Forward", "Reverse") || !grepl("^DGWAS-[0-9]+$", id)) stop("Invalid pair identifier or direction.", call. = FALSE)
    expected <- loo[loo$pair_id == id & loo$direction == direction, , drop = FALSE]
    if (nrow(expected) != row$nsnp || any(!grepl("^rs[0-9]+$", expected$SNP))) stop("Original selected SNP list does not match figure count: ", id, " ", direction, call. = FALSE)
    if (direction == "Forward") {
      f <- file.path(forward_dir, paste0(id, "_harmonised_all_flags.csv"))
      if (!file.exists(f)) stop("Missing harmonised forward input for ", id, ": ", f, call. = FALSE)
      d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
      if (!all(c("SNP", "mr_keep", "palindromic", "pval.outcome") %in% names(d)) || anyDuplicated(d$SNP)) stop("Invalid forward harmonised input: ", id, call. = FALSE)
      # Empirically inferred from the archived result, not a recovered driver.
      selected <- !is.na(d$mr_keep) & d$mr_keep & !is.na(d$palindromic) & !d$palindromic & !is.na(d$pval.outcome) & d$pval.outcome >= 1e-5
    } else {
      # Rebuilt from pre-clumped exposure instruments and the historical GERD
      # outcome, with harmonise_data(action=2), legacy strength handling and the
      # P >= 0.01 outcome filter found in 09_Documentation/Historical_R/043_helan_buchong.R. The target
      # leave-one-out list is used only for the subsequent comparison.
      d <- reverse_audit$harmonised[[id]]
      if (is.null(d) || !all(c("SNP", "mr_keep", "pval.outcome") %in% names(d)) || anyDuplicated(d$SNP)) stop("Invalid reverse harmonised input: ", id, call. = FALSE)
      selected <- !is.na(d$mr_keep) & d$mr_keep & !is.na(d$pval.outcome) & d$pval.outcome >= 1e-2
    }
    d <- d[selected, , drop = FALSE]
    if (nrow(d) != nrow(expected) || !setequal(d$SNP, expected$SNP)) stop("Original selected SNPs are missing from ", id, " ", direction, call. = FALSE)
    fit <- TwoSampleMR::mr(d, method_list = "mr_ivw")
    if (nrow(fit) != 1L) stop("Unexpected IVW result for ", id, call. = FALSE)
    bdiff <- abs(fit$b - row$b); sediff <- abs(fit$se - row$se); pdiff <- abs(fit$pval - row$pval) / max(row$pval, .Machine$double.xmin)
    lfit <- TwoSampleMR::mr_leaveoneout(d); lfit <- lfit[lfit$SNP != "All", , drop = FALSE]
    merged <- merge(expected, lfit, by = "SNP", suffixes = c("_reported", "_refit"))
    if (nrow(merged) != nrow(expected)) stop("Leave-one-out SNP mismatch for ", id, call. = FALSE)
    merged$pair_id <- id; merged$direction <- direction
    merged$beta_abs_diff <- abs(merged$b_reported - merged$b_refit); merged$se_abs_diff <- abs(merged$se_reported - merged$se_refit)
    if (fit$nsnp != row$nsnp || bdiff > tolerance || sediff > tolerance || pdiff > tolerance || any(merged$beta_abs_diff > tolerance | merged$se_abs_diff > tolerance)) stop("Reported figure result did not reproduce within tolerance: ", id, " ", direction, call. = FALSE)
    fits[[i]] <- data.frame(pair_id = id, direction = direction, SNPs = fit$nsnp, beta = fit$b, se = fit$se, pvalue = fit$pval, beta_abs_diff = bdiff, se_abs_diff = sediff, p_relative_diff = pdiff, leave_one_out_rows = nrow(merged), max_leave_one_out_beta_abs_diff = max(merged$beta_abs_diff), max_leave_one_out_se_abs_diff = max(merged$se_abs_diff))
    omissions[[i]] <- merged[, c("pair_id", "direction", "SNP", "b_reported", "se_reported", "b_refit", "se_refit", "beta_abs_diff", "se_abs_diff")]
  }
  fits <- do.call(rbind, fits); omissions <- do.call(rbind, omissions)
  if (nrow(fits) != 18L || nrow(omissions) != 584L) stop("Unexpected overall output dimensions.", call. = FALSE)
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  targets <- file.path(output_dir, c("original_figure3a_ivw_checks.csv", "original_figure3a_leave_one_out_checks.csv"))
  if (any(file.exists(targets))) stop("Output already exists; choose an empty output directory.", call. = FALSE)
  write.csv(fits, targets[1], row.names = FALSE); write.csv(omissions, targets[2], row.names = FALSE)
  message("Reproduced 18 original IVW rows and 584 leave-one-out estimates using inferred forward selection and the archived reverse outcome-P rule.")
  invisible(list(ivw = fits, leave_one_out = omissions))
}
if (sys.nframe() == 0L) reproduce_original_figure3a()
