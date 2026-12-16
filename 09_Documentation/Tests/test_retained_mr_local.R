# Local-only verification of the retained-table series, not the original Figure 3a series.
source("02_Data_Processing/00_config.R"); source("09_Documentation/Prior_audits/10_historical_mr.R")
paths <- read_study_config()
base <- file.path(paths$article_root, "New reconstruction of the article/results/mr/historical_documented_outcome_filter")
ref_path <- file.path(base, "comparison_with_retained_master.csv")
if (!file.exists(ref_path)) stop("Retained-series comparison file missing.", call. = FALSE)
ref <- read.csv(ref_path, stringsAsFactors = FALSE)
if (nrow(ref) != 21L || anyDuplicated(ref$id.outcome)) stop("Unexpected retained comparison family.", call. = FALSE)
for (i in seq_len(nrow(ref))) {
  id <- ref$id.outcome[i]; path <- file.path(base, paste0(id, "_forensic_filtered_all_flags.csv"))
  if (!file.exists(path)) stop("Missing retained-series inputs for ", id, call. = FALSE)
  dat <- read.csv(path, stringsAsFactors = FALSE); fit <- run_historical_mr(dat)$results
  if (nrow(fit) != 1L || fit$nsnp != ref$nsnp_reported[i] || abs(fit$b - ref$b_reported[i]) > 1e-9 || abs(fit$se - ref$se_reported[i]) > 1e-9 || abs(fit$pval - ref$pval_reported[i]) > max(1e-30, abs(ref$pval_reported[i]) * 1e-5)) stop("Retained IVW mismatch for ", id, call. = FALSE)
}
cat("PASS: 21 retained-series IVW counts, betas, SEs and P values. Figure 3a is a different result series.\n")
