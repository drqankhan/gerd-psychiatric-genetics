# ============================================================
# MR Figure Script (R) — Clean, non-overlapping, readable ticks
# Figures:
#   Fig1A: Forest (Top 15)
#   Fig1B: Volcano (Top 5 labeled)
#   FigS1: Forest (All outcomes)
#   FigS2: Heterogeneity (Cochran Q p-values; IVW)
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(scales)
  library(stringr)
  library(readr)
})

# -----------------------------
# 0) USER SETTINGS
# -----------------------------
# Set this to the extracted "result" folder (the parent that contains DGWAS-* directories).
# Example if you extracted result.zip to:
#   C:/Users/.../result/
# then base_dir <- "C:/Users/.../result"
base_dir <- "PATH/TO/EXTRACTED/result"   # <-- CHANGE THIS

out_dir <- file.path(base_dir, "mr_figures_clean_R")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

exposure_id_keep <- "DGWAS-5964"  # GERD exposure in your pipeline

# Clean ticks on log-scale OR axis (no scientific notation)
or_ticks <- c(0.9, 1.0, 1.1, 1.25, 1.5, 2.0, 2.5, 3.0)

# -----------------------------
# 1) HELPERS
# -----------------------------
short_label <- function(outcome, outcome_id) {
  s <- outcome
  if (is.na(s) || trimws(s) == "") s <- outcome_id
  
  s <- str_replace_all(s, "Major depressive disorder", "MDD")
  s <- str_replace_all(s, "Depression or dysthymia", "Depression/dysthymia")
  s <- str_replace_all(s, "Sleep disorders \\(combined\\)", "Sleep disorders")
  s <- str_replace_all(s, "Substance use, excluding alcohol", "Substance use (non-alcohol)")
  s <- str_replace_all(s, "Smoking dependency", "Smoking dependence")
  s <- str_replace_all(s, "Mood \\[affective\\] disorders", "Mood disorders")
  s <- str_replace_all(s, "ICD10", "ICD-10")
  s <- str_replace_all(s, "Anxiety disorders \\(more control exclusions\\)", "Anxiety (strict)")
  
  s <- str_replace_all(
    s,
    "Bipolar and major depression status:\\s*Probable Recurrent major depression \\(moderate\\).*",
    "Recurrent MDD (moderate)"
  )
  s <- str_replace_all(
    s,
    "Bipolar and major depression status:\\s*Probable Recurrent major depression \\(severe\\).*",
    "Recurrent MDD (severe)"
  )
  
  # Append numeric DGWAS code in brackets for disambiguation
  suf <- str_extract(outcome_id, "\\d+")
  if (is.na(suf)) suf <- outcome_id
  paste0(s, " [", suf, "]")
}

# Read IVW row from mr_result.csv
read_ivw_row <- function(mr_path) {
  mr <- suppressMessages(read_csv(mr_path, show_col_types = FALSE))
  mr$method <- as.character(mr$method)
  
  ivw <- mr %>% filter(trimws(method) == "Inverse variance weighted")
  if (nrow(ivw) == 0) ivw <- mr %>% filter(str_detect(tolower(method), "fixed"))
  if (nrow(ivw) == 0) ivw <- mr[1, , drop = FALSE]
  
  ivw
}

# Read heterogeneity (IVW) from H.csv if present
read_het_ivw <- function(h_path) {
  h <- suppressMessages(read_csv(h_path, show_col_types = FALSE))
  if ("method" %in% names(h)) {
    h$method <- as.character(h$method)
    ivw <- h %>% filter(str_detect(method, "Inverse variance weighted"))
    if (nrow(ivw) == 0) ivw <- h[1, , drop = FALSE]
  } else {
    ivw <- h[1, , drop = FALSE]
  }
  ivw
}

# -----------------------------
# 2) LOAD ALL OUTCOMES FROM FOLDERS
# -----------------------------
mr_files <- list.files(base_dir, pattern = "mr_result\\.csv$", recursive = TRUE, full.names = TRUE)

if (length(mr_files) == 0) {
  stop("No mr_result.csv files found. Check base_dir.")
}

df <- purrr::map_dfr(mr_files, function(mr_path) {
  folder <- dirname(mr_path)
  ivw <- read_ivw_row(mr_path)
  
  # keep only GERD exposure
  if (!("id.exposure" %in% names(ivw)) || as.character(ivw$id.exposure[1]) != exposure_id_keep) {
    return(NULL)
  }
  
  # optional heterogeneity
  h_path <- file.path(folder, "H.csv")
  q_p <- NA_real_
  if (file.exists(h_path)) {
    h_ivw <- read_het_ivw(h_path)
    if ("Q_pval" %in% names(h_ivw)) q_p <- as.numeric(h_ivw$Q_pval[1])
  }
  
  tibble(
    outcome_id = as.character(ivw$id.outcome[1]),
    outcome    = as.character(ivw$outcome[1]),
    nsnp       = as.numeric(ivw$nsnp[1]),
    b          = as.numeric(ivw$b[1]),
    se         = as.numeric(ivw$se[1]),
    pval       = as.numeric(ivw$pval[1]),
    lo_ci      = as.numeric(ivw$lo_ci[1]),
    up_ci      = as.numeric(ivw$up_ci[1]),
    Q_pval     = q_p
  )
})

if (nrow(df) == 0) stop("No rows kept after filtering exposure_id_keep (DGWAS-5964).")

# Derived OR and CI on OR scale
df <- df %>%
  mutate(
    or     = exp(b),
    or_lo  = exp(lo_ci),
    or_hi  = exp(up_ci),
    label  = short_label(outcome, outcome_id)
  ) %>%
  arrange(pval)

write_csv(df, file.path(out_dir, "MR_IVW_master_table.csv"))

# -----------------------------
# 3) FIGURE THEMES
# -----------------------------
theme_clean <- function() {
  theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0, margin = margin(b = 10)),
      axis.title = element_text(size = 13),
      axis.text  = element_text(size = 11),
      legend.position = "none"
    )
}

# -----------------------------
# 4) FIG 1A — FOREST TOP 15
# -----------------------------
top15 <- df %>% slice_head(n = 15) %>% mutate(label = fct_rev(fct_inorder(label)))

p_forest_top15 <- ggplot(top15, aes(x = or, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_errorbarh(aes(xmin = or_lo, xmax = or_hi), height = 0.15, linewidth = 0.6) +
  geom_point(size = 2.6) +
  scale_x_log10(
    breaks = or_ticks,
    labels = label_number(accuracy = 0.01)
  ) +
  labs(
    title = "Two-sample MR (IVW): GERD genetic liability → psychiatric outcomes (top 15)",
    x = "Odds ratio per 1 SD higher GERD genetic liability",
    y = NULL
  ) +
  theme_clean() +
  theme(
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
  )

ggsave(file.path(out_dir, "Fig1A_MR_IVW_forest_top15.png"), p_forest_top15, width = 11.5, height = max(6, 0.55 * nrow(top15)), dpi = 300)
ggsave(file.path(out_dir, "Fig1A_MR_IVW_forest_top15.pdf"), p_forest_top15, width = 11.5, height = max(6, 0.55 * nrow(top15)))

# -----------------------------
# 5) FIG S1 — FOREST ALL OUTCOMES
# -----------------------------
all_df <- df %>% mutate(label = fct_rev(fct_inorder(label)))

p_forest_all <- ggplot(all_df, aes(x = or, y = label)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_errorbarh(aes(xmin = or_lo, xmax = or_hi), height = 0.15, linewidth = 0.6) +
  geom_point(size = 2.3) +
  scale_x_log10(
    breaks = or_ticks,
    labels = label_number(accuracy = 0.01)
  ) +
  labs(
    title = "Supplementary: Two-sample MR (IVW) across all psychiatric outcomes",
    x = "Odds ratio per 1 SD higher GERD genetic liability",
    y = NULL
  ) +
  theme_clean()

ggsave(file.path(out_dir, "FigS1_MR_IVW_forest_all.png"), p_forest_all, width = 11.5, height = max(7, 0.45 * nrow(all_df)), dpi = 300)
ggsave(file.path(out_dir, "FigS1_MR_IVW_forest_all.pdf"), p_forest_all, width = 11.5, height = max(7, 0.45 * nrow(all_df)))

# -----------------------------
# 6) FIG 1B — VOLCANO (LABEL TOP 5 ONLY)
# -----------------------------
df_vol <- df %>%
  mutate(minuslog10p = -log10(pval)) %>%
  mutate(is_top = row_number() <= 5)

p_volcano <- ggplot(df_vol, aes(x = b, y = minuslog10p)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_point(size = 2.6) +
  geom_text(
    data = df_vol %>% filter(is_top),
    aes(label = label),
    nudge_x = 0.01,
    nudge_y = 0.2,
    size = 3.5,
    check_overlap = TRUE
  ) +
  labs(
    title = "Two-sample MR (IVW): effect size vs statistical evidence",
    x = "Effect size (beta = log OR)",
    y = "−log10(p)"
  ) +
  theme_clean()

ggsave(file.path(out_dir, "Fig1B_MR_IVW_volcano.png"), p_volcano, width = 9, height = 6.8, dpi = 300)
ggsave(file.path(out_dir, "Fig1B_MR_IVW_volcano.pdf"), p_volcano, width = 9, height = 6.8)

# -----------------------------
# 7) FIG S2 — HETEROGENEITY (Q p-values) HORIZONTAL BARS
# -----------------------------
df_het <- df %>%
  filter(!is.na(Q_pval)) %>%
  arrange(Q_pval) %>%
  mutate(label = fct_inorder(label))

p_het <- ggplot(df_het, aes(x = Q_pval, y = label)) +
  geom_vline(xintercept = 0.05, linetype = "dashed") +
  geom_col(width = 0.7) +
  labs(
    title = "Supplementary: heterogeneity diagnostics across outcomes (IVW)",
    x = "Cochran's Q p-value (IVW heterogeneity test)",
    y = NULL
  ) +
  theme_clean()

ggsave(file.path(out_dir, "FigS2_IVW_heterogeneity_Qp.png"), p_het, width = 11.5, height = max(6, 0.45 * nrow(df_het)), dpi = 300)
ggsave(file.path(out_dir, "FigS2_IVW_heterogeneity_Qp.pdf"), p_het, width = 11.5, height = max(6, 0.45 * nrow(df_het)))

message("Done. Figures and MR_IVW_master_table.csv saved to: ", out_dir)
