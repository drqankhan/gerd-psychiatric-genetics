# Check the archived locus-level psychiatric Z scores against full source files.
# Full-source mode streams the compressed files; it may take several minutes.
# This validates only available historical loci, not genome-wide sample membership.
source("02_Data_Processing/00_config.R")
source("09_Documentation/Prior_audits/12_recover_original_mtag_weights.R")
read_matching_summary_rows <- function(path, wanted, snp_column = 1L, delimiter = ",", chunk_size = 100000L) {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table.", call. = FALSE)
  if (!file.exists(path) || !length(wanted)) stop("Missing source file or wanted SNP list.", call. = FALSE)
  con <- if (grepl("[.]gz$", path, ignore.case = TRUE)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE); header <- readLines(con, n = 1L, warn = FALSE); found <- list()
  repeat {
    lines <- readLines(con, n = chunk_size, warn = FALSE)
    if (!length(lines)) break
    if (snp_column == 1L && delimiter == ",") {
      ids <- sub(",.*$", "", lines)
    } else if (snp_column == 5L && delimiter == "\t") {
      ids <- sub("^(?:[^\\t]*\\t){4}([^\\t]*).*$", "\\1", lines, perl = TRUE)
    } else stop("Unsupported source layout.", call. = FALSE)
    hits <- lines[ids %in% wanted]
    if (length(hits)) found[[length(found) + 1L]] <- hits
  }
  if (!length(found)) stop("No matching SNP IDs found in ", path, call. = FALSE)
  data.table::fread(text = paste(c(header, unlist(found, use.names = FALSE)), collapse = "\n"), sep = delimiter, showProgress = FALSE)
}
validate_original_mtag_psychiatric_sources <- function(paths = read_study_config(), source_files = NULL,
  output_dir = file.path(ensure_output_dir(paths), "original_mtag_source_audit"), tolerance = 1e-10) {
  if (!requireNamespace("data.table", quietly = TRUE)) stop("Install data.table.", call. = FALSE)
  base <- file.path(paths$article_root, "New reconstruction of the article/data/downloads/gwas")
  if (is.null(source_files)) source_files <- c(`DGWAS-5560` = file.path(base, "DGWAS-5560/DGWAS-5560.gz"), `DGWAS-4096` = file.path(base, "DGWAS-4096/finngen_R9_SLEEP.gz"), `DGWAS-7100` = file.path(base, "DGWAS-7100/DGWAS-7100.gz"))
  ids <- c("DGWAS-5560", "DGWAS-4096", "DGWAS-7100")
  if (!all(ids %in% names(source_files))) stop("Supply all three named psychiatric source files.", call. = FALSE)
  complement <- function(x) chartr("ACGT", "TGCA", x)
  results <- lapply(ids, function(id) {
    d <- read_original_mtag_locus(paths, id)
    if (!all(c("snpid", "a1", "a2", "z") %in% names(d)) || anyDuplicated(d$snpid)) stop("Invalid historical locus data: ", id, call. = FALSE)
    finngen <- id == "DGWAS-4096"
    raw <- read_matching_summary_rows(source_files[[id]], d$snpid, if (finngen) 5L else 1L, if (finngen) "\t" else ",")
    if (finngen) {
      req <- c("rsids", "alt", "ref", "beta", "sebeta", "pval"); if (!all(req %in% names(raw))) stop("Unexpected FinnGen columns.", call. = FALSE)
      data.table::setnames(raw, c("rsids", "alt", "ref", "sebeta"), c("snpid", "effect", "other", "source_se"))
    } else {
      req <- c("SNP", "effect_allele", "other_allele", "beta", "se", "pval"); if (!all(req %in% names(raw))) stop("Unexpected DMRdb columns.", call. = FALSE)
      data.table::setnames(raw, c("SNP", "effect_allele", "other_allele", "se"), c("snpid", "effect", "other", "source_se"))
    }
    if (anyDuplicated(raw$snpid)) stop("Duplicate source rsIDs require manual resolution for ", id, call. = FALSE)
    m <- merge(d, raw[, .(snpid, effect, other, beta, source_se, pval)], by = "snpid")
    pal <- (m$a1 == "A" & m$a2 == "T") | (m$a1 == "T" & m$a2 == "A") | (m$a1 == "C" & m$a2 == "G") | (m$a1 == "G" & m$a2 == "C"); m <- m[!pal]
    s <- ifelse((m$a1 == m$effect & m$a2 == m$other) | (m$a1 == complement(m$effect) & m$a2 == complement(m$other)), 1L,
      ifelse((m$a1 == m$other & m$a2 == m$effect) | (m$a1 == complement(m$other) & m$a2 == complement(m$effect)), -1L, NA_integer_))
    valid <- !is.na(s) & is.finite(m$z) & is.finite(m$beta) & is.finite(m$source_se) & m$source_se > 0 & is.finite(m$pval) & m$pval > 0 & m$pval <= 1
    m <- m[valid]; s <- s[valid]
    if (nrow(m) < 20L) stop("Too few compatible source variants for ", id, call. = FALSE)
    d_beta <- abs(m$z - s * m$beta / m$source_se)
    d_p <- abs(m$z - s * sign(m$beta) * qnorm(m$pval / 2, lower.tail = FALSE))
    if (max(d_beta) > tolerance) stop("Historical source beta/SE does not match archived Z for ", id, call. = FALSE)
    data.frame(dataset_id = id, original_locus_rows = nrow(d), matched_unambiguous = nrow(m), beta_se_median_abs_Z_diff = median(d_beta), beta_se_max_abs_Z_diff = max(d_beta), p_derived_median_abs_Z_diff = median(d_p), p_derived_max_abs_Z_diff = max(d_p))
  })
  results <- do.call(rbind, results)
  if (!is.null(output_dir)) {
    if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    target <- file.path(output_dir, "historical_psychiatric_Z_source_checks.csv")
    if (file.exists(target)) stop("Output already exists; choose an empty output directory.", call. = FALSE)
    write.csv(results, target, row.names = FALSE); message("Wrote ", target)
  }
  results
}
if (sys.nframe() == 0L) print(validate_original_mtag_psychiatric_sources(), row.names = FALSE)
