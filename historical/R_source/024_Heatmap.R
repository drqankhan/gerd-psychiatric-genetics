Sys.setenv(LANGUAGE = "en")
# ============================================================
# Colocalization heatmap (PP.H4.abf) for GERD (DGWAS-5964)
# Rows = outcomes, columns = lead SNP loci, cells = PP.H4
# Saves PNG + PDF in your Susie folder
# ============================================================

# 1) Packages
pkgs <- c("readr", "dplyr", "tidyr", "stringr", "ggplot2", "pheatmap", "tibble")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# 2) Your Windows folder (use forward slashes)
base_dir <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Initial Draft/Susie"

# 3) Input file (must exist inside base_dir)
infile <- file.path(base_dir, "DGWAS-5964_coloc_abf_results_20251223_173951.csv")

# 4) Output folder
outdir <- file.path(base_dir, "coloc_heatmap_outputs")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Optional: normalize paths (good for Windows)
infile <- normalizePath(infile, mustWork = TRUE)
outdir <- normalizePath(outdir, mustWork = FALSE)

# 5) Parameters you can tune
pp4_threshold <- 0.80   # strong shared signal cutoff (try 0.7 or 0.6 if too few)
max_loci      <- 40     # keep at most this many loci (columns) in the heatmap

# ------------------------------------------------------------
# Read data
# ------------------------------------------------------------
df <- readr::read_csv(infile, show_col_types = FALSE)

# Sanity checks
required_cols <- c("Outcome", "Lead_SNP", "PP.H4.abf")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

cat("Input:", infile, "\n")
cat("Rows:", nrow(df), "\n")
cat("Unique outcomes:", dplyr::n_distinct(df$Outcome), "\n")
cat("Unique loci (Lead_SNP):", dplyr::n_distinct(df$Lead_SNP), "\n")
cat("Max PP.H4:", max(df$`PP.H4.abf`, na.rm = TRUE), "\n\n")

# ------------------------------------------------------------
# Choose loci to show: keep loci where max(PP.H4) >= threshold
# ------------------------------------------------------------
loci_keep <- df %>%
  group_by(Lead_SNP) %>%
  summarise(max_pp4 = max(`PP.H4.abf`, na.rm = TRUE), .groups = "drop") %>%
  filter(max_pp4 >= pp4_threshold) %>%
  arrange(desc(max_pp4)) %>%
  slice_head(n = max_loci) %>%
  pull(Lead_SNP)

if (length(loci_keep) == 0) {
  stop(
    "No loci passed PP.H4 threshold = ", pp4_threshold,
    ". Try lowering pp4_threshold to 0.7 or 0.6."
  )
}

cat("Loci kept for heatmap:", length(loci_keep), "\n\n")

# ------------------------------------------------------------
# Build Outcome x Lead_SNP matrix of PP.H4
# If duplicates exist, take max per Outcome x Lead_SNP
# ------------------------------------------------------------
df_hm <- df %>%
  filter(Lead_SNP %in% loci_keep) %>%
  group_by(Outcome, Lead_SNP) %>%
  summarise(PP_H4 = max(`PP.H4.abf`, na.rm = TRUE), .groups = "drop")

mat_df <- df_hm %>%
  tidyr::pivot_wider(
    names_from = Lead_SNP,
    values_from = PP_H4,
    values_fill = 0
  ) %>%
  arrange(Outcome)

outcome_names <- mat_df$Outcome
mat <- as.matrix(mat_df[, setdiff(colnames(mat_df), "Outcome"), drop = FALSE])
rownames(mat) <- outcome_names

# OPTIONAL: if you want readable outcome labels, define a mapping like:
# trait_map <- c("DGWAS-120"="Anxiety", "DGWAS-166"="Depression")
# rownames(mat) <- ifelse(rownames(mat) %in% names(trait_map),
#                         trait_map[rownames(mat)], rownames(mat))

# ------------------------------------------------------------
# Save clustered heatmap (pheatmap)
# Mark very strong PP.H4 >= 0.90 with "*"
# ------------------------------------------------------------
stars <- ifelse(mat >= 0.90, "*", "")

png_file <- file.path(outdir, paste0(
  "coloc_PP4_heatmap_thr", pp4_threshold, "_top", length(loci_keep), ".png"
))
pdf_file <- file.path(outdir, paste0(
  "coloc_PP4_heatmap_thr", pp4_threshold, "_top", length(loci_keep), ".pdf"
))

# PNG
png(png_file, width = 2200, height = 1400, res = 220)
pheatmap::pheatmap(
  mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 10,
  fontsize_col = 7,
  border_color = NA,
  main = paste0("Colocalization heatmap (PP.H4) | threshold ≥ ", pp4_threshold),
  display_numbers = stars,
  number_color = "black"
)
dev.off()

# PDF
pdf(pdf_file, width = 14, height = 8)
pheatmap::pheatmap(
  mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 10,
  fontsize_col = 7,
  border_color = NA,
  main = paste0("Colocalization heatmap (PP.H4) | threshold ≥ ", pp4_threshold),
  display_numbers = stars,
  number_color = "black"
)
dev.off()

cat("Saved heatmaps:\n", png_file, "\n", pdf_file, "\n\n")

# ------------------------------------------------------------
# Optional: ggplot heatmap (more styling control)
# ------------------------------------------------------------
df_long <- as.data.frame(mat) %>%
  tibble::rownames_to_column("Outcome") %>%
  tidyr::pivot_longer(-Outcome, names_to = "Lead_SNP", values_to = "PP_H4")

p <- ggplot(df_long, aes(x = Lead_SNP, y = Outcome, fill = PP_H4)) +
  geom_tile() +
  labs(
    title = paste0("Colocalization (PP.H4) heatmap | PP.H4 ≥ ", pp4_threshold),
    x = "Lead SNP locus",
    y = "Outcome",
    fill = "PP.H4"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    panel.grid = element_blank()
  )

ggplot_file <- file.path(outdir, "coloc_PP4_heatmap_ggplot.png")
ggsave(ggplot_file, p, width = 14, height = 6, dpi = 300)

cat("Saved ggplot heatmap:\n", ggplot_file, "\n")

# ------------------------------------------------------------
# If you get "file not found", run this to confirm the CSV name:
# list.files(base_dir, pattern = "\\.csv$", full.names = TRUE)
# ------------------------------------------------------------


############################################################################################### Heatmap with Disorder names

Sys.setenv(LANGUAGE = "en")

# ============================================================
# Colocalization heatmap (PP.H4.abf) for GERD (DGWAS-5964)
# Rows = outcomes, columns = lead SNP loci, cells = PP.H4
# Saves PNG + PDF in your Susie folder
# ============================================================

# 1) Packages
pkgs <- c("readr", "dplyr", "tidyr", "stringr", "ggplot2", "pheatmap", "tibble")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# 2) Your Windows folder (use forward slashes)
base_dir <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Initial Draft/Susie"

# 3) Input file (must exist inside base_dir)
infile <- file.path(base_dir, "DGWAS-5964_coloc_abf_results_20251223_173951.csv")

# 4) Output folder
outdir <- file.path(base_dir, "coloc_heatmap_outputs")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Optional: normalize paths (good for Windows)
infile <- normalizePath(infile, mustWork = TRUE)
outdir <- normalizePath(outdir, mustWork = FALSE)

# 5) Parameters you can tune
pp4_threshold <- 0.80   # strong shared signal cutoff (try 0.7 or 0.6 if too few)
max_loci      <- 40     # keep at most this many loci (columns) in the heatmap

# ------------------------------------------------------------
# Read data
# ------------------------------------------------------------
df <- readr::read_csv(infile, show_col_types = FALSE)

# Sanity checks
required_cols <- c("Outcome", "Lead_SNP", "PP.H4.abf")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

cat("Input:", infile, "\n")
cat("Rows:", nrow(df), "\n")
cat("Unique outcomes:", dplyr::n_distinct(df$Outcome), "\n")
cat("Unique loci (Lead_SNP):", dplyr::n_distinct(df$Lead_SNP), "\n")
cat("Max PP.H4:", max(df$`PP.H4.abf`, na.rm = TRUE), "\n\n")

# ------------------------------------------------------------
# Choose loci to show: keep loci where max(PP.H4) >= threshold
# ------------------------------------------------------------
loci_keep <- df %>%
  group_by(Lead_SNP) %>%
  summarise(max_pp4 = max(`PP.H4.abf`, na.rm = TRUE), .groups = "drop") %>%
  filter(max_pp4 >= pp4_threshold) %>%
  arrange(desc(max_pp4)) %>%
  slice_head(n = max_loci) %>%
  pull(Lead_SNP)

if (length(loci_keep) == 0) {
  stop(
    "No loci passed PP.H4 threshold = ", pp4_threshold,
    ". Try lowering pp4_threshold to 0.7 or 0.6."
  )
}

cat("Loci kept for heatmap:", length(loci_keep), "\n\n")

# ------------------------------------------------------------
# Build Outcome x Lead_SNP matrix of PP.H4
# If duplicates exist, take max per Outcome x Lead_SNP
# ------------------------------------------------------------
df_hm <- df %>%
  filter(Lead_SNP %in% loci_keep) %>%
  group_by(Outcome, Lead_SNP) %>%
  summarise(PP_H4 = max(`PP.H4.abf`, na.rm = TRUE), .groups = "drop")

mat_df <- df_hm %>%
  tidyr::pivot_wider(
    names_from = Lead_SNP,
    values_from = PP_H4,
    values_fill = 0
  ) %>%
  arrange(Outcome)

outcome_names <- mat_df$Outcome
mat <- as.matrix(mat_df[, setdiff(colnames(mat_df), "Outcome"), drop = FALSE])
rownames(mat) <- outcome_names

# ------------------------------------------------------------
# NEW: Replace DGWAS IDs with readable labels
# (Paste-in mapping based on your Rg figure)
# ------------------------------------------------------------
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

# Replace rownames with readable labels (keeps ID if not found)
rownames(mat) <- ifelse(rownames(mat) %in% names(trait_map),
                        trait_map[rownames(mat)],
                        rownames(mat))

# Prevent duplicated row names (since multiple DGWAS IDs map to same label)
rownames(mat) <- make.unique(rownames(mat))

# ------------------------------------------------------------
# Save clustered heatmap (pheatmap)
# Mark very strong PP.H4 >= 0.90 with "*"
# ------------------------------------------------------------
stars <- ifelse(mat >= 0.90, "*", "")

png_file <- file.path(outdir, paste0(
  "coloc_PP4_heatmap_thr", pp4_threshold, "_top", length(loci_keep), ".png"
))
pdf_file <- file.path(outdir, paste0(
  "coloc_PP4_heatmap_thr", pp4_threshold, "_top", length(loci_keep), ".pdf"
))

# PNG
png(png_file, width = 2200, height = 1400, res = 220)
pheatmap::pheatmap(
  mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 10,
  fontsize_col = 7,
  border_color = NA,
  main = paste0("Colocalization heatmap (PP.H4) | threshold ≥ ", pp4_threshold),
  display_numbers = stars,
  number_color = "black"
)
dev.off()

# PDF
pdf(pdf_file, width = 14, height = 8)
pheatmap::pheatmap(
  mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 10,
  fontsize_col = 7,
  border_color = NA,
  main = paste0("Colocalization heatmap (PP.H4) | threshold ≥ ", pp4_threshold),
  display_numbers = stars,
  number_color = "black"
)
dev.off()

cat("Saved heatmaps:\n", png_file, "\n", pdf_file, "\n\n")

# ------------------------------------------------------------
# Optional: ggplot heatmap (more styling control)
# ------------------------------------------------------------
df_long <- as.data.frame(mat) %>%
  tibble::rownames_to_column("Outcome") %>%
  tidyr::pivot_longer(-Outcome, names_to = "Lead_SNP", values_to = "PP_H4")

p <- ggplot(df_long, aes(x = Lead_SNP, y = Outcome, fill = PP_H4)) +
  geom_tile() +
  labs(
    title = paste0("Colocalization (PP.H4) heatmap | PP.H4 ≥ ", pp4_threshold),
    x = "Lead SNP locus",
    y = "Outcome",
    fill = "PP.H4"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    panel.grid = element_blank()
  )

ggplot_file <- file.path(outdir, "coloc_PP4_heatmap_ggplot.png")
ggsave(ggplot_file, p, width = 14, height = 6, dpi = 300)

cat("Saved ggplot heatmap:\n", ggplot_file, "\n")

# ------------------------------------------------------------
# If you get "file not found", run this to confirm the CSV name:
# list.files(base_dir, pattern = "\\.csv$", full.names = TRUE)
# ------------------------------------------------------------



#####################################################################Heatmap with one disorder one row: Keep one row per disorder by aggregating DGWAS datasets
#Instead of showing DGWAS-166, 369, 7100, 7101 separately, you create one “Anxiety disorders” row.
#How to aggregate?
#Recommended: take the maximum PP.H4 across DGWAS datasets for each locus (conservative for “evidence exists”).
#Alternative: take the mean/median PP.H4 (more “average evidence”, but can dilute strong signals).
#This produces the cleanest, reviewer-friendly figure: one disorder = one row.

Sys.setenv(LANGUAGE = "en")

# ============================================================
# Colocalization heatmap (PP.H4.abf) for GERD (DGWAS-5964)
# OPTION 1: Aggregate multiple DGWAS datasets into ONE row per trait
# Rows = traits, columns = lead SNP loci, cells = aggregated PP.H4 (max)
# Output: BOTH PNG + PDF (clustered pheatmap + optional ggplot PNG)
# ============================================================

# 1) Packages
pkgs <- c("readr", "dplyr", "tidyr", "stringr", "ggplot2", "pheatmap", "tibble")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# 2) Your Windows folder (use forward slashes)
base_dir <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Initial Draft/Susie"

# 3) Input file (must exist inside base_dir)
infile <- file.path(base_dir, "DGWAS-5964_coloc_abf_results_20251223_173951.csv")

# 4) Output folder
outdir <- file.path(base_dir, "coloc_heatmap_outputs_trait_aggregated")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Optional: normalize paths (good for Windows)
infile <- normalizePath(infile, mustWork = TRUE)
outdir <- normalizePath(outdir, mustWork = FALSE)

# 5) Parameters you can tune
pp4_threshold <- 0.80   # keep loci where max(PP.H4) >= this across traits
max_loci      <- 40     # show at most this many loci (columns)
star_cutoff   <- 0.90   # add "*" to cells with PP.H4 >= this
agg_fun       <- "max"  # "max" recommended; other choices: "mean", "median"

# ------------------------------------------------------------
# Read data
# ------------------------------------------------------------
df <- readr::read_csv(infile, show_col_types = FALSE)

# Sanity checks
required_cols <- c("Outcome", "Lead_SNP", "PP.H4.abf")
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

cat("Input:", infile, "\n")
cat("Rows:", nrow(df), "\n")
cat("Unique outcomes (DGWAS IDs):", dplyr::n_distinct(df$Outcome), "\n")
cat("Unique loci (Lead_SNP):", dplyr::n_distinct(df$Lead_SNP), "\n")
cat("Max PP.H4:", max(df$`PP.H4.abf`, na.rm = TRUE), "\n\n")

# ------------------------------------------------------------
# Map DGWAS IDs -> trait labels (from your Rg figure)
# Anything not in map keeps original Outcome as its label
# ------------------------------------------------------------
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

df <- df %>%
  mutate(trait = ifelse(Outcome %in% names(trait_map), trait_map[Outcome], Outcome))

# ------------------------------------------------------------
# Choose loci to show (based on max PP.H4 across ALL DGWAS rows)
# This is just for selecting a manageable set of columns.
# ------------------------------------------------------------
loci_keep <- df %>%
  group_by(Lead_SNP) %>%
  summarise(max_pp4 = max(`PP.H4.abf`, na.rm = TRUE), .groups = "drop") %>%
  filter(max_pp4 >= pp4_threshold) %>%
  arrange(desc(max_pp4)) %>%
  slice_head(n = max_loci) %>%
  pull(Lead_SNP)

if (length(loci_keep) == 0) {
  stop(
    "No loci passed PP.H4 threshold = ", pp4_threshold,
    ". Try lowering pp4_threshold to 0.7 or 0.6."
  )
}

cat("Loci kept for heatmap:", length(loci_keep), "\n\n")

# ------------------------------------------------------------
# Aggregate to ONE row per trait:
# For each (trait, locus), combine multiple DGWAS datasets
# Default aggregation: max PP.H4 (best for 'evidence exists')
# ------------------------------------------------------------
agg_fn <- switch(
  agg_fun,
  "max"    = function(x) max(x, na.rm = TRUE),
  "mean"   = function(x) mean(x, na.rm = TRUE),
  "median" = function(x) median(x, na.rm = TRUE),
  stop("agg_fun must be one of: 'max', 'mean', 'median'")
)

df_hm <- df %>%
  filter(Lead_SNP %in% loci_keep) %>%
  group_by(trait, Lead_SNP) %>%
  summarise(PP_H4 = agg_fn(`PP.H4.abf`), .groups = "drop")

# Build matrix
mat_df <- df_hm %>%
  tidyr::pivot_wider(
    names_from = Lead_SNP,
    values_from = PP_H4,
    values_fill = 0
  ) %>%
  arrange(trait)

trait_names <- mat_df$trait
mat <- as.matrix(mat_df[, setdiff(colnames(mat_df), "trait"), drop = FALSE])
rownames(mat) <- trait_names

# Optional: make rownames unique (should already be unique after trait aggregation)
rownames(mat) <- make.unique(rownames(mat))

# ------------------------------------------------------------
# Save clustered heatmap (pheatmap) as BOTH PNG + PDF
# Mark very strong PP.H4 >= star_cutoff with "*"
# ------------------------------------------------------------
stars <- ifelse(mat >= star_cutoff, "*", "")

png_file <- file.path(outdir, paste0(
  "coloc_PP4_heatmap_TRAIT_AGG_", agg_fun,
  "_thr", pp4_threshold, "_top", length(loci_keep), ".png"
))
pdf_file <- file.path(outdir, paste0(
  "coloc_PP4_heatmap_TRAIT_AGG_", agg_fun,
  "_thr", pp4_threshold, "_top", length(loci_keep), ".pdf"
))

# PNG
png(png_file, width = 2400, height = 1400, res = 220)
pheatmap::pheatmap(
  mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 11,
  fontsize_col = 7,
  border_color = NA,
  main = paste0("Colocalization heatmap (PP.H4) | trait-aggregated | threshold ≥ ", pp4_threshold),
  display_numbers = stars,
  number_color = "black"
)
dev.off()

# PDF
pdf(pdf_file, width = 14, height = 8)
pheatmap::pheatmap(
  mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 11,
  fontsize_col = 7,
  border_color = NA,
  main = paste0("Colocalization heatmap (PP.H4) | trait-aggregated | threshold ≥ ", pp4_threshold),
  display_numbers = stars,
  number_color = "black"
)
dev.off()

cat("Saved clustered heatmaps:\n", png_file, "\n", pdf_file, "\n\n")

# ------------------------------------------------------------
# Optional: ggplot heatmap (also saved as PNG) — clean style
# ------------------------------------------------------------
df_long <- as.data.frame(mat) %>%
  tibble::rownames_to_column("Trait") %>%
  tidyr::pivot_longer(-Trait, names_to = "Lead_SNP", values_to = "PP_H4")

p <- ggplot(df_long, aes(x = Lead_SNP, y = Trait, fill = PP_H4)) +
  geom_tile() +
  labs(
    title = paste0("Colocalization (PP.H4) heatmap | trait-aggregated | PP.H4 ≥ ", pp4_threshold),
    x = "Lead SNP locus",
    y = "Trait",
    fill = "PP.H4"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    panel.grid = element_blank()
  )

ggplot_png <- file.path(outdir, paste0(
  "coloc_PP4_heatmap_TRAIT_AGG_", agg_fun,
  "_thr", pp4_threshold, "_top", length(loci_keep), "_ggplot.png"
))
ggsave(ggplot_png, p, width = 14, height = 6, dpi = 300)

cat("Saved ggplot heatmap PNG:\n", ggplot_png, "\n")

# ------------------------------------------------------------
# Troubleshooting: if you get "file not found", run:
# list.files(base_dir, pattern = "\\.csv$", full.names = TRUE)
# ------------------------------------------------------------


candidates <- list.files(base, recursive = TRUE,
                         pattern = "rg|genetic|correlation|ldsc",
                         ignore.case = TRUE,
                         full.names = TRUE)
head(candidates, 100)
