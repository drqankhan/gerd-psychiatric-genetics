# No network or full GWAS required. Run from the repository root.
source("02_Data_Processing/04_acquire_mtag_inputs.R")
if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest.")
root <- tempfile("mtag-acquisition-test-")
p <- list(article_root = root)
on.exit_cleanup <- function() unlink(root, recursive = TRUE)
tryCatch({
  missing <- acquire_mtag_inputs(p, ids = "MTAG_HM3")
  stopifnot(missing$status == "missing", !dir.exists(root))
  target <- missing$local_path[1]
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  writeLines("not the reference", target)
  stopifnot(acquire_mtag_inputs(p, ids = "MTAG_HM3")$status == "checksum_mismatch")
  result <- try(acquire_mtag_inputs(p, ids = "MTAG_HM3", download = TRUE), silent = TRUE)
  stopifnot(inherits(result, "try-error"), identical(readLines(target), "not the reference"))
  unlink(target)
  bad_transfer <- function(url, destfile, ...) { writeLines("not the reference", destfile); 0L }
  result <- try(acquire_mtag_inputs(p, ids = "MTAG_HM3", download = TRUE, .download_file = bad_transfer), silent = TRUE)
  stopifnot(inherits(result, "try-error"), !file.exists(target), !length(list.files(dirname(target), all.files = TRUE, pattern = "^\\.mtag-download-")))
  cat("PASS: acquisition dry run, mismatch refusal and failed-download cleanup.\n")
}, finally = on.exit_cleanup())
