# Verify the locally held variant-level summary extracts used by Figure 3.
# The extracts contain FinnGen-derived data and are not hosted in this repo.
check_figure3_input_hashes <- function(input_dir = "01_Source_Data/Local_restricted/mr_figure3") {
  if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest.", call. = FALSE)
  manifest <- read.csv("01_Source_Data/Reported_results/figure3_input_sha256.csv", stringsAsFactors = FALSE)
  if (nrow(manifest) != 19L || anyDuplicated(manifest$relative_file) || any(grepl("(^/|[.][.])", manifest$relative_file))) stop("Invalid input manifest.", call. = FALSE)
  f <- file.path(input_dir, manifest$relative_file)
  manifest$status <- vapply(seq_along(f), function(i) {
    if (!file.exists(f[i])) return("missing")
    if (digest::digest(file = f[i], algo = "sha256") == manifest$sha256[i]) "verified" else "checksum_mismatch"
  }, character(1))
  print(manifest[, c("relative_file", "status")], row.names = FALSE)
  invisible(manifest)
}
if (sys.nframe() == 0L) check_figure3_input_hashes()
