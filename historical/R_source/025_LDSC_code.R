Sys.setenv(LANGUAGE = "en")

# ============================================================
# Extract LDSC genetic correlation (rg) results for GERD (GRED)
# from GRED_DGWAS-*.txt / *.log and create:
# 1) rg_results_LDSC.csv
# 2) Figure_Rg_barplot_LDSC.png
# 3) Figure_Rg_barplot_LDSC.pdf
# ============================================================

# 1) Packages
pkgs <- c("readr", "dplyr", "stringr", "purrr", "ggplot2", "forcats", "tibble")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# 2) Folder containing the LDSC outputs
ldsc_dir <- "X:/application/dis-dis/ldsc-master/raw_data3"

# 3) Output folder (save next to LDSC outputs)
outdir <- file.path(ldsc_dir, "rg_summary_outputs")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# 4) Trait mapping (DGWAS ID -> readable disorder name)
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
# Helper: parse ONE LDSC output file
# ------------------------------------------------------------
parse_ldsc_rg_file <- function(path) {
  txt <- readLines(path, warn = FALSE)
  
  # DGWAS ID from filename: "GRED_DGWAS-72." or "GRED_DGWAS-72..log"
  fname <- basename(path)
  dgw_id <- stringr::str_extract(fname, "DGWAS-\\d+")
  if (is.na(dgw_id)) dgw_id <- NA_character_
  
  # Extract rg and se from: "Genetic Correlation: 0.5043 (0.0201)"
  rg_line <- txt[stringr::str_detect(txt, "^Genetic Correlation:")]
  rg <- se <- NA_real_
  if (length(rg_line) > 0) {
    rg <- as.numeric(stringr::str_match(rg_line[1], "Genetic Correlation:\\s*([\\-0-9\\.eE]+)")[,2])
    se <- as.numeric(stringr::str_match(rg_line[1], "\\(([\\-0-9\\.eE]+)\\)")[,2])
  }
  
  # Extract p from: "P: 1.5244e-139"
  p_line <- txt[stringr::str_detect(txt, "^P:")]
  p <- NA_real_
  if (length(p_line) > 0) {
    p <- as.numeric(stringr::str_match(p_line[1], "^P:\\s*([\\-0-9\\.eE]+)")[,2])
  }
  
  # If not found above, fallback: parse the "Summary of Genetic Correlation Results" row
  if (is.na(rg) || is.na(se) || is.na(p)) {
    # find line AFTER header row that contains "...sumstats.gz"
    idx <- which(stringr::str_detect(txt, "^Summary of Genetic Correlation Results"))
    if (length(idx) > 0) {
      # search subsequent lines for one containing "sumstats.gz"
      sub <- txt[(idx[1]+1):min(length(txt), idx[1]+10)]
      row <- sub[stringr::str_detect(sub, "sumstats\\.gz")]
      if (length(row) > 0) {
        # split on whitespace
        parts <- strsplit(stringr::str_squish(row[1]), "\\s+")[[1]]
        # expected: p1 p2 rg se z p ...
        # p1=1, p2=2, rg=3, se=4, z=5, p=6
        if (length(parts) >= 6) {
          rg <- as.numeric(parts[3])
          se <- as.numeric(parts[4])
          p  <- as.numeric(parts[6])
        }
      }
    }
  }
  
  tibble::tibble(
    file = path,
    dgw_id = dgw_id,
    trait = ifelse(!is.na(dgw_id) & dgw_id %in% names(trait_map), trait_map[dgw_id], dgw_id),
    rg = rg,
    se = se,
    p = p
  )
}

# ------------------------------------------------------------
# 1) List LDSC files
# ------------------------------------------------------------
files <- list.files(
  ldsc_dir,
  pattern = "^GRED_DGWAS-.*(\\.txt|\\.log)$",
  full.names = TRUE
)

if (length(files) == 0) {
  stop("No LDSC files found in: ", ldsc_dir,
       "\nExpected names like: GRED_DGWAS-72.txt or GRED_DGWAS-72..log")
}

cat("Found LDSC files:", length(files), "\n")

# ------------------------------------------------------------
# 2) Parse all files
# ------------------------------------------------------------
rg_df <- purrr::map_dfr(files, parse_ldsc_rg_file)

# Basic QC
bad <- rg_df %>% filter(is.na(rg) | is.na(se) | is.na(p) | is.na(dgw_id))
if (nrow(bad) > 0) {
  warning("Some files could not be fully parsed (rg/se/p or dgw_id missing). Check:\n",
          paste(bad$file, collapse = "\n"))
}

# Add CI and significance stars (Bonferroni)
rg_df <- rg_df %>%
  mutate(
    ci_low = rg - 1.96*se,
    ci_high = rg + 1.96*se
  )

# Bonferroni threshold based on number of DGWAS tests
n_tests <- rg_df %>% distinct(dgw_id) %>% nrow()
alpha_bonf <- 0.05 / n_tests

rg_df <- rg_df %>%
  mutate(sig = ifelse(!is.na(p) & p < alpha_bonf, "*", ""))

# Save CSV
csv_out <- file.path(outdir, "rg_results_LDSC_from_raw_data3.csv")
readr::write_csv(rg_df %>% arrange(desc(rg)), csv_out)

cat("Saved Rg table:\n", csv_out, "\n")

# ------------------------------------------------------------
# 3) Plot like the example (single method = LDSC)
# ------------------------------------------------------------
plot_df <- rg_df %>%
  filter(!is.na(trait), !is.na(rg)) %>%
  group_by(trait) %>%
  summarise(
    rg = mean(rg, na.rm=TRUE),      # if duplicates per trait exist, average them
    se = sqrt(mean(se^2, na.rm=TRUE)), # conservative pooled SE
    p_min = min(p, na.rm=TRUE),
    sig = ifelse(p_min < alpha_bonf, "*", ""),
    .groups = "drop"
  ) %>%
  mutate(
    ci_low = rg - 1.96*se,
    ci_high = rg + 1.96*se,
    trait = forcats::fct_reorder(trait, rg)
  )

p <- ggplot(plot_df, aes(x = trait, y = rg)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.2) +
  geom_text(aes(label = sig, y = ci_high + 0.02), size = 5) +
  labs(
    x = "Psychiatric trait",
    y = expression(r[g]),
    title = "Genetic correlation (LDSC) between GERD and psychiatric traits"
  ) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))

png_out <- file.path(outdir, "Figure_Rg_barplot_LDSC.png")
pdf_out <- file.path(outdir, "Figure_Rg_barplot_LDSC.pdf")

ggsave(png_out, p, width = 11, height = 6, dpi = 300)
ggsave(pdf_out, p, width = 11, height = 6)

cat("Saved plots:\n", png_out, "\n", pdf_out, "\n")
cat("Bonferroni threshold used: 0.05 / ", n_tests, " = ", alpha_bonf, "\n", sep = "")
##################################################################################################################################





Sys.setenv(LANGUAGE = "en")

# ============================================================
# LDSC-only pipeline (YOUR PATHS) to generate:
# 1) LDSC rg summary CSV (from raw_data3 GRED_DGWAS-*.txt/.log)
# 2) Publication-style Rg barplot (PNG + PDF)
# 3) PP.H4 colocalization heatmap with trait-aggregation (PNG + PDF)
#
# Uses your folders:
#   LDSC outputs (rg logs/txt): X:/application/dis-dis/ldsc-master/raw_data3
#   LDSC munged sumstats (DGWAS): X:/application/dis-dis/ldsc-master/raw_data2
#   GERD munged sumstats:        X:/application/dis-dis/ldsc-master/GRED.sumstats.gz
#   Coloc ABF results CSV:       C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Initial Draft/Susie/
#                                DGWAS-5964_coloc_abf_results_20251223_173951.csv
# ============================================================

# -----------------------------
# 1) Packages
# -----------------------------
pkgs <- c("readr","dplyr","tidyr","stringr","purrr","tibble",
          "ggplot2","forcats","pheatmap")
to_install <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(to_install)) install.packages(to_install)
invisible(lapply(pkgs, library, character.only = TRUE))

# -----------------------------
# 2) YOUR PATHS (do not change unless folders moved)
# -----------------------------
ldsc_master <- "X:/application/dis-dis/ldsc-master"
ldsc_raw_data2 <- file.path(ldsc_master, "raw_data2")   # DGWAS-*.sumstats.gz
ldsc_raw_data3 <- file.path(ldsc_master, "raw_data3")   # GRED_DGWAS-*.txt/.log outputs
gwas_gerd <- file.path(ldsc_master, "GRED.sumstats.gz")  # phenotype 2 in your logs

# Your coloc ABF results (PP.H4.abf)
susie_dir <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Initial Draft/Susie"
coloc_csv <- file.path(susie_dir, "DGWAS-5964_coloc_abf_results_20251223_173951.csv")

# Outputs
outdir_ldsc <- file.path(ldsc_raw_data3, "LDSC_outputs_for_paper")
dir.create(outdir_ldsc, showWarnings = FALSE, recursive = TRUE)

outdir_coloc <- file.path(susie_dir, "coloc_heatmap_outputs_LDSC_only")
dir.create(outdir_coloc, showWarnings = FALSE, recursive = TRUE)

# -----------------------------
# 3) Trait mapping (DGWAS ID -> readable trait)
# -----------------------------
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

# ============================================================
# PART A — LDSC rg: parse your existing GRED_DGWAS-*.txt/.log files
# ============================================================

# 4) Find LDSC rg files
rg_files <- list.files(
  ldsc_raw_data3,
  pattern = "^GRED_DGWAS-.*(\\.txt|\\.log)$",
  full.names = TRUE
)

if (length(rg_files) == 0) {
  stop("No LDSC rg files found in: ", ldsc_raw_data3,
       "\nExpected names like: GRED_DGWAS-72.txt or GRED_DGWAS-72..log")
}

cat("Found LDSC rg files:", length(rg_files), "\n")

# 5) Parser for one file
parse_ldsc_file <- function(path) {
  txt <- readLines(path, warn = FALSE)
  
  # DGWAS ID from filename
  id <- str_extract(basename(path), "DGWAS-\\d+")
  if (is.na(id)) id <- NA_character_
  
  # "Genetic Correlation: 0.5043 (0.0201)"
  rg_line <- txt[str_detect(txt, "^Genetic Correlation:")]
  rg <- se <- NA_real_
  if (length(rg_line) > 0) {
    rg <- as.numeric(str_match(rg_line[1], "Genetic Correlation:\\s*([\\-0-9\\.eE]+)")[,2])
    se <- as.numeric(str_match(rg_line[1], "\\(([\\-0-9\\.eE]+)\\)")[,2])
  }
  
  # "P: 1.5244e-139"
  p_line <- txt[str_detect(txt, "^P:")]
  p <- NA_real_
  if (length(p_line) > 0) {
    p <- as.numeric(str_match(p_line[1], "^P:\\s*([\\-0-9\\.eE]+)")[,2])
  }
  
  # Fallback: parse "Summary of Genetic Correlation Results" table row
  if (is.na(rg) || is.na(se) || is.na(p)) {
    idx <- which(str_detect(txt, "^Summary of Genetic Correlation Results"))
    if (length(idx) > 0) {
      sub <- txt[(idx[1]+1):min(length(txt), idx[1]+15)]
      row <- sub[str_detect(sub, "sumstats\\.gz")]
      if (length(row) > 0) {
        parts <- strsplit(str_squish(row[1]), "\\s+")[[1]]
        # p1 p2 rg se z p ...
        if (length(parts) >= 6) {
          rg <- as.numeric(parts[3])
          se <- as.numeric(parts[4])
          p  <- as.numeric(parts[6])
        }
      }
    }
  }
  
  tibble(
    DGWAS_ID = id,
    Trait = ifelse(!is.na(id) && id %in% names(trait_map), trait_map[id], id),
    rg = rg,
    se = se,
    p = p,
    file = path
  )
}

rg_df <- purrr::map_dfr(rg_files, parse_ldsc_file)

# QC
bad <- rg_df %>% filter(is.na(DGWAS_ID) | is.na(rg) | is.na(se) | is.na(p))
if (nrow(bad) > 0) {
  warning("Some files could not be fully parsed (missing ID/rg/se/p). Check these files:\n",
          paste(bad$file, collapse = "\n"))
}

# add CI + significance
rg_df <- rg_df %>%
  mutate(
    ci_low = rg - 1.96 * se,
    ci_high = rg + 1.96 * se
  )

n_tests <- rg_df %>% distinct(DGWAS_ID) %>% nrow()
alpha_bonf <- 0.05 / n_tests

rg_df <- rg_df %>%
  mutate(sig = ifelse(!is.na(p) & p < alpha_bonf, "*", ""))

# Save LDSC table
rg_csv <- file.path(outdir_ldsc, "LDSC_rg_results_from_raw_data3.csv")
readr::write_csv(rg_df %>% arrange(desc(rg)), rg_csv)
cat("Saved LDSC rg table:\n", rg_csv, "\n")

# 6) Trait-aggregated plot (one bar per TRAIT, not per DGWAS dataset)
plot_df <- rg_df %>%
  filter(!is.na(Trait), !is.na(rg), !is.na(se)) %>%
  group_by(Trait) %>%
  summarise(
    rg = mean(rg, na.rm = TRUE),
    # conservative pooled SE (RMS)
    se = sqrt(mean(se^2, na.rm = TRUE)),
    p_min = min(p, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    ci_low = rg - 1.96 * se,
    ci_high = rg + 1.96 * se,
    sig = ifelse(p_min < alpha_bonf, "*", ""),
    Trait = forcats::fct_reorder(Trait, rg)
  )

p_rg <- ggplot(plot_df, aes(x = Trait, y = rg)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.2) +
  geom_text(aes(label = sig, y = ci_high + 0.02), size = 5) +
  labs(
    x = "Psychiatric trait (GERD vs trait)",
    y = expression(r[g]),
    title = "Genetic correlation (LDSC) between GERD and psychiatric traits",
    subtitle = paste0("Bonferroni: 0.05 / ", n_tests, " = ", signif(alpha_bonf, 3))
  ) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))

rg_png <- file.path(outdir_ldsc, "Figure_Rg_barplot_LDSC_only.png")
rg_pdf <- file.path(outdir_ldsc, "Figure_Rg_barplot_LDSC_only.pdf")
ggsave(rg_png, p_rg, width = 11, height = 6, dpi = 300)
ggsave(rg_pdf, p_rg, width = 11, height = 6)

cat("Saved LDSC-only Rg plots:\n", rg_png, "\n", rg_pdf, "\n\n")

# ============================================================
# PART B — Coloc heatmap (PP.H4.abf) using your coloc CSV
# Trait-aggregate to one row per trait (max across DGWAS datasets)
# ============================================================

# 7) Read coloc file
coloc <- readr::read_csv(coloc_csv, show_col_types = FALSE)

# Detect ID column: either "id" or "Outcome"
id_col <- if ("id" %in% names(coloc)) "id" else if ("Outcome" %in% names(coloc)) "Outcome" else NA_character_
if (is.na(id_col)) stop("Cannot find id column in coloc CSV. Expected 'id' or 'Outcome'.")

# Required columns
req_coloc <- c("Lead_SNP", "PP.H4.abf")
miss_coloc <- setdiff(req_coloc, names(coloc))
if (length(miss_coloc) > 0) stop("Missing required columns in coloc CSV: ", paste(miss_coloc, collapse = ", "))

# standardize + trait label
coloc2 <- coloc %>%
  mutate(
    DGWAS_ID = .data[[id_col]],
    Trait = ifelse(DGWAS_ID %in% names(trait_map), trait_map[DGWAS_ID], DGWAS_ID)
  )

# Heatmap parameters
pp4_threshold <- 0.80   # loci keep threshold
max_loci <- 40

# Choose loci where max PP.H4 >= threshold (across all rows)
loci_keep <- coloc2 %>%
  group_by(Lead_SNP) %>%
  summarise(max_pp4 = max(`PP.H4.abf`, na.rm = TRUE), .groups = "drop") %>%
  filter(max_pp4 >= pp4_threshold) %>%
  arrange(desc(max_pp4)) %>%
  slice_head(n = max_loci) %>%
  pull(Lead_SNP)

if (length(loci_keep) == 0) {
  stop("No loci passed PP.H4 threshold = ", pp4_threshold, ". Lower pp4_threshold to 0.7 or 0.6.")
}

# Trait-aggregated: one row per Trait x Lead_SNP using max PP.H4
hm_df <- coloc2 %>%
  filter(Lead_SNP %in% loci_keep) %>%
  group_by(Trait, Lead_SNP) %>%
  summarise(PP_H4 = max(`PP.H4.abf`, na.rm = TRUE), .groups = "drop")

mat_df <- hm_df %>%
  tidyr::pivot_wider(names_from = Lead_SNP, values_from = PP_H4, values_fill = 0) %>%
  arrange(Trait)

mat <- as.matrix(mat_df[, setdiff(names(mat_df), "Trait"), drop = FALSE])
rownames(mat) <- mat_df$Trait

# Stars for very strong PP.H4
stars <- ifelse(mat >= 0.90, "*", "")

hm_png <- file.path(outdir_coloc, paste0("coloc_PP4_heatmap_LDSConly_thr", pp4_threshold, "_top", length(loci_keep), ".png"))
hm_pdf <- file.path(outdir_coloc, paste0("coloc_PP4_heatmap_LDSConly_thr", pp4_threshold, "_top", length(loci_keep), ".pdf"))

png(hm_png, width = 2400, height = 1400, res = 240)
pheatmap::pheatmap(
  mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 11,
  fontsize_col = 7,
  border_color = NA,
  main = paste0("Colocalization heatmap (PP.H4) | Trait-aggregated | threshold ≥ ", pp4_threshold),
  display_numbers = stars,
  number_color = "black"
)
dev.off()

pdf(hm_pdf, width = 14, height = 8)
pheatmap::pheatmap(
  mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize_row = 11,
  fontsize_col = 7,
  border_color = NA,
  main = paste0("Colocalization heatmap (PP.H4) | Trait-aggregated | threshold ≥ ", pp4_threshold),
  display_numbers = stars,
  number_color = "black"
)
dev.off()

cat("Saved PP.H4 heatmaps (trait-aggregated):\n", hm_png, "\n", hm_pdf, "\n\n")

# ------------------------------------------------------------
# OPTIONAL: confirm the exact LDSC call you used (from your logs)
# Example (DO NOT run unless you want to re-run LDSC):
# ./ldsc.py --ref-ld-chr ../eur_w_ld_chr/ --w-ld-chr ../eur_w_ld_chr/ \
# --rg ../raw_data2/DGWAS-72.sumstats.gz,../GRED.sumstats.gz \
# --out ../raw_data3/GRED_DGWAS-72.
# ------------------------------------------------------------
