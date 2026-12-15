# Run from the repository root, e.g. open Original_article.Rproj in RStudio.
read_study_config <- function(path = Sys.getenv("STUDY_PATHS", "config/paths.local.R")) {
  if (!file.exists(path)) stop("Missing ", path, ". Copy config/paths.example.R and configure it.", call. = FALSE)
  env <- new.env(parent = baseenv())
  source(path, local = env, encoding = "UTF-8")
  if (!exists("study_paths", envir = env, inherits = FALSE)) stop("study_paths is not defined.", call. = FALSE)
  paths <- get("study_paths", envir = env, inherits = FALSE)
  fields <- c("article_root", "figures_root", "initial_draft_root", "z_data_root", "gtex_root", "ukb_raw_root", "original_figure3a", "original_figure5de", "original_coloc_root", "original_mtag", "output_root")
  if (!is.list(paths) || !all(fields %in% names(paths))) stop("Configuration is missing fields: ", paste(setdiff(fields, names(paths)), collapse = ", "), call. = FALSE)
  if (!all(c("DGWAS-5560", "DGWAS-4096", "DGWAS-7100") %in% names(paths$original_mtag))) stop("Original MTAG trait names are incomplete.", call. = FALSE)
  paths
}
ensure_output_dir <- function(paths) {
  if (!dir.exists(paths$output_root)) dir.create(paths$output_root, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(paths$output_root)) stop("Cannot create output directory: ", paths$output_root)
  paths$output_root
}
