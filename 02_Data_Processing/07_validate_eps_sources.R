# Verify original EPS source files by SHA-256 without reading participant records.
source("02_Data_Processing/00_config.R")
validate_eps_sources <- function(paths = read_study_config(),
  manifest_file = "09_Documentation/eps_source_manifest.csv") {
  if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest.", call. = FALSE)
  if (is.null(paths$eps_root) || !nzchar(paths$eps_root)) stop("Set eps_root in config/paths.local.R.", call. = FALSE)
  manifest <- read.csv(manifest_file, stringsAsFactors = FALSE)
  m <- manifest[manifest$type == "file", , drop = FALSE]
  if (!nrow(m) || anyDuplicated(m$relative_path) || any(grepl("(^/|(^|/)\\.\\.(/|$))", m$relative_path))) stop("Invalid EPS source manifest.", call. = FALSE)
  paths_on_disk <- file.path(paths$eps_root, m$relative_path)
  m$status <- vapply(seq_along(paths_on_disk), function(i) {
    f <- paths_on_disk[i]
    if (!file.exists(f)) return("missing")
    if (identical(tolower(digest::digest(file = f, algo = "sha256")), tolower(m$sha256[i]))) "verified" else "checksum_mismatch"
  }, character(1))
  print(m[, c("relative_path", "status")], row.names = FALSE)
  invisible(m)
}
if (sys.nframe() == 0L) validate_eps_sources()
