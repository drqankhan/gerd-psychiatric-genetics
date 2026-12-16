# Check, or explicitly download, the public summary-statistic inputs used by
# 09_Documentation/Prior_audits/14_reconstruct_original_mtag.R. Never downloads merely when sourced.
# The DMRdb files are format-specific public mirrors of third-party GWASs.
source("02_Data_Processing/00_config.R")
mtag_source_manifest <- function(paths = read_study_config()) {
  project <- file.path(paths$article_root, "New reconstruction of the article")
  gwas <- file.path(project, "data/downloads/gwas")
  data.frame(
    id = c("GERD_GCST90000514", "DGWAS-5560", "DGWAS-4096", "DGWAS-7100", "MTAG_HM3"),
    url = c(
      "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000514/GCST90000514_buildGRCh37.tsv.gz",
      "https://www.inbirg.com/download_gwas/DGWAS-5560.gz",
      "https://storage.googleapis.com/finngen-public-data-r9/summary_stats/finngen_R9_SLEEP.gz",
      "https://www.inbirg.com/download_gwas/DGWAS-7100.gz",
      "https://raw.githubusercontent.com/JonJala/mtag/9e17f3cf1fbcf57b6bc466daefdc51fd0de3c5dc/ld_ref_panel/eur_w_ld_chr/w_hm3.snplist"),
    local_path = c(
      file.path(gwas, "GERD_MTAG_HISTORICAL_GCST90000514/GCST90000514_buildGRCh37.tsv.gz"),
      file.path(gwas, "DGWAS-5560/DGWAS-5560.gz"),
      file.path(gwas, "DGWAS-4096/finngen_R9_SLEEP.gz"),
      file.path(gwas, "DGWAS-7100/DGWAS-7100.gz"),
      file.path(project, "tools/MTAG/ld_ref_panel/eur_w_ld_chr/w_hm3.snplist")),
    sha256 = c(
      "5ac0f86f59693382f2acb591b1e4cf01ad173f23ff83738312785aacda49a4c0",
      "439f53f2892d5aee0fd534ddb6a728de1458dcb7cd80cbbe5734b569214160af",
      "525c4ed99c735ebb5316a5c509fac13bf16115da5d05b7bfac15104326b896dc",
      "1426dff700d1dd9451a6c90c49a37439c93c63794c4e533fc0ba618881ce389d",
      "ec73fca0b696e8beba465b51e52911676fcade375bcc9475d99c0ec30509d3ed"),
    stringsAsFactors = FALSE
  )
}
acquire_mtag_inputs <- function(paths = read_study_config(),
  ids = c("GERD_GCST90000514", "DGWAS-5560", "DGWAS-4096", "DGWAS-7100", "MTAG_HM3"),
  download = FALSE, .download_file = utils::download.file) {
  if (!is.function(.download_file)) stop(".download_file must be a function.", call. = FALSE)
  if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest.", call. = FALSE)
  if (!is.logical(download) || length(download) != 1L || is.na(download)) stop("download must be TRUE or FALSE.", call. = FALSE)
  m <- mtag_source_manifest(paths)
  if (!length(ids) || anyDuplicated(ids) || !all(ids %in% m$id)) stop("Unknown or duplicated input IDs.", call. = FALSE)
  m <- m[match(ids, m$id), , drop = FALSE]
  if (anyDuplicated(m$local_path)) stop("Duplicate destination paths.", call. = FALSE)
  m$status <- NA_character_
  for (i in seq_len(nrow(m))) {
    f <- m$local_path[i]
    if (file.exists(f)) {
      m$status[i] <- if (identical(tolower(digest::digest(file = f, algo = "sha256")), m$sha256[i])) "verified_existing" else "checksum_mismatch"
      if (download && m$status[i] == "checksum_mismatch") stop("Existing file checksum mismatch; it was not overwritten: ", f, call. = FALSE)
      next
    }
    if (!download) { m$status[i] <- "missing"; next }
    if (!grepl("^https://", m$url[i])) stop("Non-HTTPS source refused.", call. = FALSE)
    if (!dir.exists(dirname(f))) dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(dirname(f))) stop("Cannot create destination directory for ", f, call. = FALSE)
    tmp <- tempfile(pattern = ".mtag-download-", tmpdir = dirname(f))
    # Cleanup applies whether a network, checksum, or copy step fails.
    tryCatch({
      message("Downloading ", m$id[i], " from ", m$url[i])
      rc <- .download_file(m$url[i], destfile = tmp, mode = "wb", method = "libcurl", quiet = FALSE)
      if (!identical(as.integer(rc), 0L) || !file.exists(tmp)) stop("Download failed for ", m$id[i], call. = FALSE)
      actual <- tolower(digest::digest(file = tmp, algo = "sha256"))
      if (!identical(actual, m$sha256[i])) stop("Downloaded checksum mismatch for ", m$id[i], "; source may have changed.", call. = FALSE)
      if (file.exists(f) || !file.copy(tmp, f, overwrite = FALSE)) stop("Destination exists or cannot be created: ", f, call. = FALSE)
      m$status[i] <- "downloaded_and_verified"
    }, finally = if (file.exists(tmp)) unlink(tmp))
  }
  rownames(m) <- NULL
  m
}
