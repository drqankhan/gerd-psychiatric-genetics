# Forensic MR helper: a related historical project library applied an outcome-P filter.
# The exact historical bidirectional driver was not recovered. This function requires
# already harmonised instruments and is not an independent causal validation.
historical_outcome_filter <- function(dat, threshold = 0.01) {
  if (!is.data.frame(dat) || !all(c("pval.outcome", "mr_keep") %in% names(dat))) stop("Expected harmonised data with pval.outcome and mr_keep.", call. = FALSE)
  if (!is.numeric(dat$pval.outcome) || length(threshold) != 1L || !is.finite(threshold) || threshold < 0 || threshold > 1) stop("Invalid outcome P values or threshold.", call. = FALSE)
  if (any(dat$pval.outcome < 0 | dat$pval.outcome > 1, na.rm = TRUE)) stop("Outcome P values must be between 0 and 1.", call. = FALSE)
  keep <- !is.na(dat$pval.outcome) & dat$pval.outcome >= threshold & !is.na(dat$mr_keep) & dat$mr_keep
  dat[keep, , drop = FALSE]
}
run_historical_mr <- function(harmonised_data, methods = c("mr_ivw"), threshold = 0.01) {
  if (!requireNamespace("TwoSampleMR", quietly = TRUE)) stop("Install the TwoSampleMR package first.", call. = FALSE)
  selected <- historical_outcome_filter(harmonised_data, threshold)
  if (!nrow(selected)) stop("No variants remain after the historical filter.", call. = FALSE)
  list(results = TwoSampleMR::mr(selected, method_list = methods), input_variants = nrow(harmonised_data), retained_variants = nrow(selected), selection = "historical outcome P >= 0.01")
}
