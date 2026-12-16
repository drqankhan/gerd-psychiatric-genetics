Sys.setenv(LANGUAGE = "en")

# ============================================================
# SUPPLEMENTARY TABLES from MAIN coloc ABF CSV (DGWAS-5964)
# Robust version:
# - No rename/all_of issues
# - Avoids masked rename() by using dplyr::rename explicitly
# - Outputs have clear, reader-friendly column names
# ============================================================

# 1) Packages
pkgs <- c("readr", "dplyr", "tidyr", "stringr")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# 2) Paths
base_dir <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Initial Draft/Susie"
infile   <- file.path(base_dir, "DGWAS-5964_coloc_abf_results_20251223_173951.csv")

outdir <- file.path(base_dir, "coloc_supplementary_tables")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

infile <- normalizePath(infile, mustWork = TRUE)
outdir <- normalizePath(outdir, mustWork = FALSE)

# 3) Parameters
pp4_threshold <- 0.80
agg_fun <- "max"  # "max" recommended; or "mean"/"median"

# 4) Trait mapping
trait_map <- c(
  "DGWAS-166"  = "Anxiety disorders",
  "DGWAS-369"  = "Anxiety disorders",
  "DGWAS-7100" = "Anxiety disorders",
  "DGWAS-7101" = "Anxiety disorders",
  "DGWAS-113"  = "Depression",
  "DGWAS-5560" = "Depression",
  "DGWAS-72"   = "Depression",
  "DGWAS-5561" = "Major depressive disorder",
  "DGWAS-5562" = "Major depressive disorder",
  "DGWAS-6163" = "Major depressive disorder",
  "DGWAS-6164" = "Major depressive disorder",
  "DGWAS-3348" = "Mental disorder",
  "DGWAS-79"   = "Mental disorder",
  "DGWAS-104"  = "Mood disorders",
  "DGWAS-2591" = "Mood disorders",
  "DGWAS-120"  = "Sleep disorders",
  "DGWAS-4096" = "Sleep disorders",
  "DGWAS-4100" = "Smoking dependency",
  "DGWAS-1587" = "Somatoform disorder",
  "DGWAS-2627" = "Substance use",
  "DGWAS-546"  = "Substance use"
)

# ------------------------------------------------------------
# Read main file
# ------------------------------------------------------------
df0 <- readr::read_csv(infile, show_col_types = FALSE)
cat("Columns in file:\n", paste(names(df0), collapse = ", "), "\n\n")

# Detect columns
id_col   <- if ("id" %in% names(df0)) "id" else if ("Outcome" %in% names(df0)) "Outcome" else NA_character_
lead_col <- if ("Lead_SNP" %in% names(df0)) "Lead_SNP" else NA_character_

if (is.na(id_col)) stop("Cannot find ID column. Expected 'id' or 'Outcome'.")
if (is.na(lead_col)) stop("Cannot find locus column 'Lead_SNP'.")

required_pp <- c("PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf")
missing_pp <- setdiff(required_pp, names(df0))
if (length(missing_pp) > 0) stop("Missing PP columns: ", paste(missing_pp, collapse = ", "))

# ------------------------------------------------------------
# Standardize internal columns (safe, no rename)
# ------------------------------------------------------------
df <- df0 %>%
  dplyr::mutate(
    dgw_id   = .data[[id_col]],
    locus_id = .data[[lead_col]],
    trait    = ifelse(dgw_id %in% names(trait_map), trait_map[dgw_id], dgw_id)
  )

# Helper: keep only columns that exist
keep_cols <- function(.data, cols) dplyr::select(.data, dplyr::any_of(cols))

# Helper: select first, then dplyr::rename to readable names (prevents "object not found")
make_readable <- function(.data) {
  .data %>%
    keep_cols(c("dgw_id","trait","locus_id","nsnps",
                "PP.H0.abf","PP.H1.abf","PP.H2.abf","PP.H3.abf","PP.H4.abf")) %>%
    dplyr::rename(
      DGWAS_ID = dgw_id,
      Trait = trait,
      Lead_SNP = locus_id,
      N_SNPs_in_region = nsnps,
      PP_H0_no_association = `PP.H0.abf`,
      PP_H1_GERD_only = `PP.H1.abf`,
      PP_H2_trait_only = `PP.H2.abf`,
      PP_H3_two_distinct_signals = `PP.H3.abf`,
      PP_H4_shared_causal_variant = `PP.H4.abf`
    )
}

# ============================================================
# S1: Top locus per DGWAS dataset (max PP.H4)
# ============================================================
supp_S1 <- df %>%
  group_by(dgw_id) %>%
  slice_max(order_by = `PP.H4.abf`, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(`PP.H4.abf`)) %>%
  make_readable()

s1_file <- file.path(outdir, "Supplementary_Table_S1_top_locus_per_DGWAS_dataset.csv")
readr::write_csv(supp_S1, s1_file)

# ============================================================
# S2: All strong signals (PP.H4 >= threshold)
# ============================================================
supp_S2 <- df %>%
  filter(`PP.H4.abf` >= pp4_threshold) %>%
  arrange(desc(`PP.H4.abf`)) %>%
  make_readable()

s2_file <- file.path(outdir, paste0("Supplementary_Table_S2_all_signals_PP_H4_ge_", pp4_threshold, ".csv"))
readr::write_csv(supp_S2, s2_file)

# ============================================================
# S3: Trait-aggregated (one row per trait x locus)
# ============================================================
agg_fn <- switch(
  agg_fun,
  "max"    = function(x) max(x, na.rm = TRUE),
  "mean"   = function(x) mean(x, na.rm = TRUE),
  "median" = function(x) median(x, na.rm = TRUE),
  stop("agg_fun must be one of: 'max', 'mean', 'median'")
)

supp_S3 <- df %>%
  group_by(trait, locus_id) %>%
  summarise(
    PP_H4_aggregated = agg_fn(`PP.H4.abf`),
    DGWAS_datasets_in_trait = paste(sort(unique(dgw_id)), collapse = ";"),
    N_datasets = dplyr::n_distinct(dgw_id),
    .groups = "drop"
  ) %>%
  arrange(desc(PP_H4_aggregated)) %>%
  dplyr::rename(
    Trait = trait,
    Lead_SNP = locus_id
  )

s3_file <- file.path(outdir, paste0("Supplementary_Table_S3_trait_aggregated_", agg_fun, ".csv"))
readr::write_csv(supp_S3, s3_file)

# ------------------------------------------------------------
cat("\nSaved supplementary CSV files in:\n", outdir, "\n\n")
cat("S1:", s1_file, "\n")
cat("S2:", s2_file, "\n")
cat("S3:", s3_file, "\n")
