# ============================================================
# Supplementary mediation package builder (FIX3: real full CSV schema)
# Bacteria / lipid traits -> GERD -> psychiatric outcomes
# ============================================================

suppressPackageStartupMessages({
  library(readr)
  library(readxl)
  library(openxlsx)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(forcats)
})

# -----------------------------
# Paths
# -----------------------------
mediation_root <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Initial Draft/Final Article/Mediation analysis"
outdir <- file.path(mediation_root, "Supplementary_Mediation_Output_fix3_fullcsv")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# Prefer *_with_indirect_calc.csv, fall back to base csv if needed
choose_existing <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) stop("None of these files were found:\n", paste(paths, collapse = "\n"))
  hit[1]
}

gut_file <- choose_existing(c(
  file.path(mediation_root, "Mediation_Significant_Gut_GERD_Psych_with_indirect_calc.csv"),
  file.path(mediation_root, "Mediation_Significant_Gut_GERD_Psych.csv")
))

lipid_file <- choose_existing(c(
  file.path(mediation_root, "Mediation_Significant_metabolism_GERD_Psych_with_indirect_calc.csv"),
  file.path(mediation_root, "Mediation_Significant_metabolism_GERD_Psych.csv")
))

codebook_file <- file.path(mediation_root, "Supplementary_ExposureCodebook.xlsx")
workbook_file <- file.path(mediation_root, "Supplementary_Tables_MR_Mediation_GERD_Psych_v2.xlsx")

# -----------------------------
# Helpers
# -----------------------------
fmt_num <- function(x, digits = 3) {
  ifelse(is.na(x), "NA", formatC(x, format = "f", digits = digits))
}

fmt_p <- function(p) {
  out <- ifelse(is.na(p), "NA",
                ifelse(p < 0.001, formatC(p, format = "e", digits = 2), fmt_num(p, 3)))
  out
}

short_outcome <- function(x) {
  out <- x
  out <- gsub("Anxiety disorders — stricter controls", "ANX-SC", out, fixed = TRUE)
  out <- gsub("Anxiety disorders — all cases", "ANX-AC", out, fixed = TRUE)
  out <- gsub("Anxiety disorders — ICD10 F40–F42", "ANX", out, fixed = TRUE)
  out <- gsub("Anxiety disorders — ICD10 F41", "ANX-F41", out, fixed = TRUE)
  out <- gsub("Depression", "DEP", out, fixed = TRUE)
  out <- gsub("Depression (broad)", "DEP-B", out, fixed = TRUE)
  out <- gsub("Depression or dysthymia", "DEP-DYS", out, fixed = TRUE)
  out <- gsub("Major depressive disorder (ICD10 coded)", "MDD-ICD", out, fixed = TRUE)
  out <- gsub("Major depressive disorder (probable)", "pMDD", out, fixed = TRUE)
  out <- gsub("Recurrent major depression", "rMDD", out, fixed = TRUE)
  out <- gsub("Any mental disorder", "AMD", out, fixed = TRUE)
  out <- gsub("Mood [affective] disorders", "MOOD", out, fixed = TRUE)
  out <- gsub("Sleep disorders (combined)", "SLE-C", out, fixed = TRUE)
  out <- gsub("Smoking dependency", "SMK", out, fixed = TRUE)
  out <- gsub("Somatoform disorder", "SOM", out, fixed = TRUE)
  out <- gsub("Substance use — excluding alcohol", "SUD", out, fixed = TRUE)
  out
}

clean_exposure <- function(x) {
  x <- trimws(x)
  x <- gsub("^\\s+|\\s+$", "", x)
  x <- gsub("_", "_", x, fixed = TRUE)
  x
}

looks_like_code <- function(x) {
  grepl("^(GUT|LIPID|LIP|MET)\\d+$", x, ignore.case = TRUE) |
    grepl("^gut\\s*\\d+$", x, ignore.case = TRUE) |
    grepl("^lipid\\s*\\d+$", x, ignore.case = TRUE)
}

# -----------------------------
# Read sources
# -----------------------------
codebook <- if (file.exists(codebook_file)) readxl::read_excel(codebook_file) else tibble()
if (nrow(codebook) > 0) {
  codebook <- codebook %>%
    transmute(code = as.character(code),
              exposure_full = as.character(exposure_full),
              gwas_id = as.character(gwas_id))
}

gut_raw <- readr::read_csv(gut_file, show_col_types = FALSE)
lipid_raw <- readr::read_csv(lipid_file, show_col_types = FALSE)

# -----------------------------
# Standardize full-result CSV schema
# -----------------------------
standardize_full_csv <- function(df, domain_label, codebook = NULL) {
  required <- c("id.X", "exposure_X", "id.M", "mediator_M", "id.Y", "outcome_Y",
                "indirect_effect", "se_indirect", "p_indirect", "mediation_proportion")
  miss <- setdiff(required, names(df))
  if (length(miss) > 0) {
    stop("Missing required columns in ", domain_label, " data: ", paste(miss, collapse = ", "))
  }

  dat <- df %>%
    mutate(
      exposure_id = as.character(`id.X`),
      exposure = as.character(exposure_X),
      mediator = as.character(mediator_M),
      outcome = as.character(outcome_Y),
      indirect_beta = as.numeric(indirect_effect),
      indirect_se = as.numeric(se_indirect),
      indirect_p = as.numeric(p_indirect),
      mediated_pct = as.numeric(mediation_proportion),
      total_beta = suppressWarnings(as.numeric(if ("b_total" %in% names(df)) b_total else NA)),
      total_p = suppressWarnings(as.numeric(if ("p_total" %in% names(df)) p_total else NA)),
      direct_beta = suppressWarnings(as.numeric(if ("direct_effect" %in% names(df)) direct_effect else NA))
    ) %>%
    select(exposure_id, exposure, mediator, outcome, indirect_beta, indirect_se, indirect_p,
           mediated_pct, total_beta, total_p, direct_beta, everything())

  # Optional fallback to codebook only when exposure looks like a code or is missing
  if (!is.null(codebook) && nrow(codebook) > 0) {
    dat <- dat %>%
      left_join(codebook %>% select(gwas_id, exposure_full), by = c("exposure_id" = "gwas_id")) %>%
      mutate(exposure = ifelse(is.na(exposure) | !nzchar(exposure) | looks_like_code(exposure), exposure_full, exposure)) %>%
      select(-exposure_full)
  }

  dat %>%
    mutate(
      exposure = clean_exposure(exposure),
      outcome_short = short_outcome(outcome),
      outcome_display = stringr::str_wrap(outcome_short, width = 16),
      exposure_display = stringr::str_wrap(exposure, width = 40),
      indirect_lo = indirect_beta - 1.96 * indirect_se,
      indirect_hi = indirect_beta + 1.96 * indirect_se,
      indirect_ci = paste0(fmt_num(indirect_beta), " [", fmt_num(indirect_lo), ", ", fmt_num(indirect_hi), "]"),
      p_display = fmt_p(indirect_p),
      mediated_display = paste0(fmt_num(mediated_pct, 1), "%"),
      sig = ifelse(!is.na(indirect_p) & indirect_p < 0.05, "*", ""),
      domain = domain_label
    ) %>%
    arrange(indirect_p, desc(abs(indirect_beta)), outcome, exposure)
}

gut_full <- standardize_full_csv(gut_raw, "Gut microbiota traits", codebook)
lipid_full <- standardize_full_csv(lipid_raw, "Lipid / metabolic traits", codebook)

# Save cleaned plot data for checking
readr::write_csv(gut_full, file.path(outdir, "plot_data_gut_full.csv"))
readr::write_csv(lipid_full, file.path(outdir, "plot_data_lipid_full.csv"))

# -----------------------------
# Colors
# -----------------------------
outcome_levels <- unique(c(gut_full$outcome_short, lipid_full$outcome_short))
pal <- c(
  "ANX-SC" = "#1b9e77", "ANX-AC" = "#d95f02", "ANX" = "#7570b3", "ANX-F41" = "#e7298a",
  "DEP" = "#66a61e", "DEP-B" = "#e6ab02", "DEP-DYS" = "#a6761d", "MDD-ICD" = "#666666",
  "pMDD" = "#1f78b4", "rMDD" = "#b2df8a", "AMD" = "#fb9a99", "MOOD" = "#cab2d6",
  "SLE-C" = "#6a3d9a", "SMK" = "#ff7f00", "SOM" = "#b15928", "SUD" = "#8dd3c7"
)
# Any unknown outcomes get black
missing_pal <- setdiff(outcome_levels, names(pal))
if (length(missing_pal) > 0) {
  for (nm in missing_pal) pal[[nm]] <- "#333333"
}

# -----------------------------
# Plot function (table + forest)
# -----------------------------
make_page_plot <- function(df_page, title_text) {
  n <- nrow(df_page)
  dfp <- df_page %>% mutate(y = rev(seq_len(n)))

  xmin <- min(dfp$indirect_lo, na.rm = TRUE)
  xmax <- max(dfp$indirect_hi, na.rm = TRUE)
  xpad <- 0.22 * (xmax - xmin)
  if (!is.finite(xpad) || xpad <= 0) xpad <- 0.02

  x_exposure <- xmin - 5.8 * xpad
  x_outcome  <- xmin - 2.4 * xpad
  x_ci_text  <- xmax + 0.40 * xpad
  x_p_text   <- xmax + 2.10 * xpad
  x_med_text <- xmax + 3.55 * xpad

  ggplot(dfp, aes(x = indirect_beta, y = y, color = outcome_short)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, color = "grey50") +
    geom_errorbarh(aes(xmin = indirect_lo, xmax = indirect_hi), height = 0.18, linewidth = 0.6) +
    geom_point(size = 2.3) +
    geom_text(aes(x = x_exposure, label = exposure_display), inherit.aes = FALSE,
              y = dfp$y, hjust = 0, size = 3.0, color = "black", lineheight = 0.95) +
    geom_text(aes(x = x_outcome, label = outcome_display), inherit.aes = FALSE,
              y = dfp$y, hjust = 0, size = 3.0, color = "black", lineheight = 0.95) +
    geom_text(aes(x = x_ci_text, label = indirect_ci), inherit.aes = FALSE,
              y = dfp$y, hjust = 0, size = 3.0, color = "black") +
    geom_text(aes(x = x_p_text, label = p_display), inherit.aes = FALSE,
              y = dfp$y, hjust = 0, size = 3.0, color = "black") +
    geom_text(aes(x = x_med_text, label = mediated_display), inherit.aes = FALSE,
              y = dfp$y, hjust = 0, size = 3.0, color = "black") +
    geom_text(aes(x = x_med_text + 0.55 * xpad, label = sig), inherit.aes = FALSE,
              y = dfp$y, hjust = 0, size = 4.2, color = "red") +
    annotate("text", x = x_exposure, y = n + 1.35, label = "Exposure", hjust = 0, fontface = "bold", size = 3.4) +
    annotate("text", x = x_outcome,  y = n + 1.35, label = "Outcome", hjust = 0, fontface = "bold", size = 3.4) +
    annotate("text", x = (xmin + xmax) / 2, y = n + 1.35, label = "Indirect effect [95% CI]", fontface = "bold", size = 3.4) +
    annotate("text", x = x_p_text,   y = n + 1.35, label = "P", hjust = 0, fontface = "bold", size = 3.4) +
    annotate("text", x = x_med_text, y = n + 1.35, label = "Mediated", hjust = 0, fontface = "bold", size = 3.4) +
    annotate("segment", x = x_exposure, xend = x_med_text + 1.1 * xpad, y = n + 0.78, yend = n + 0.78, linewidth = 0.5) +
    scale_color_manual(values = pal, drop = FALSE) +
    scale_x_continuous(limits = c(x_exposure, x_med_text + 1.25 * xpad)) +
    scale_y_continuous(limits = c(0.5, n + 1.7)) +
    labs(title = title_text) +
    theme_minimal(base_size = 10) +
    theme(
      axis.title = element_blank(),
      axis.text.x = element_text(size = 9),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 12, hjust = 0),
      legend.position = "none",
      plot.margin = margin(10, 120, 10, 220)
    )
}

save_paginated <- function(df, prefix, title_prefix, per_page = 12) {
  n <- nrow(df)
  pages <- split(df, ceiling(seq_len(n) / per_page))
  out_paths <- character(length(pages))

  for (i in seq_along(pages)) {
    page_df <- pages[[i]]
    ttl <- paste0(title_prefix, " (page ", i, " of ", length(pages), ")")
    p <- make_page_plot(page_df, ttl)

    png_path <- file.path(outdir, sprintf("%s_page_%02d.png", prefix, i))
    pdf_path <- file.path(outdir, sprintf("%s_page_%02d.pdf", prefix, i))

    h <- max(5.5, 0.60 * nrow(page_df) + 1.8)
    ggsave(png_path, p, width = 17, height = h, dpi = 600, bg = "white")
    ggsave(pdf_path, p, width = 17, height = h, device = cairo_pdf, bg = "white")
    out_paths[i] <- png_path

    if (i == 1) print(p)  # show first page in RStudio Plots pane
  }

  out_paths
}

# -----------------------------
# Save figures
# -----------------------------
gut_pngs <- save_paginated(gut_full, "Supplementary_Figure_Gut", "Supplementary Figure: Gut microbiota traits -> GERD -> psychiatric outcomes", per_page = 12)
lipid_pngs <- save_paginated(lipid_full, "Supplementary_Figure_Lipid", "Supplementary Figure: Lipid / metabolic traits -> GERD -> psychiatric outcomes", per_page = 12)

# -----------------------------
# Save workbook
# -----------------------------
wb <- createWorkbook()

addWorksheet(wb, "Readme")
writeData(wb, "Readme", data.frame(
  item = c(
    "Scope",
    "Gut source",
    "Lipid source",
    "Codebook",
    "Output folder",
    "Figure columns",
    "Figure pagination"
  ),
  detail = c(
    "Supplementary mediation package for bacteria/lipid traits -> GERD -> psychiatric outcomes",
    gut_file,
    lipid_file,
    if (file.exists(codebook_file)) codebook_file else "Not used",
    outdir,
    "Exposure, Outcome, Indirect effect [95% CI], P, Mediated",
    "12 rows per page"
  ),
  stringsAsFactors = FALSE
))

addWorksheet(wb, "Gut_full_results")
writeData(wb, "Gut_full_results", gut_full)

addWorksheet(wb, "Lipid_full_results")
writeData(wb, "Lipid_full_results", lipid_full)

# Try to include curated top sheets for convenience if workbook exists
if (file.exists(workbook_file)) {
  shs <- readxl::excel_sheets(workbook_file)
  if ("Figure_PanelA_Gut_Top12" %in% shs) {
    addWorksheet(wb, "Gut_top12_curated")
    writeData(wb, "Gut_top12_curated", readxl::read_excel(workbook_file, sheet = "Figure_PanelA_Gut_Top12"))
  }
  if ("Figure_PanelB_Lipid_Top15" %in% shs) {
    addWorksheet(wb, "Lipid_top15_curated")
    writeData(wb, "Lipid_top15_curated", readxl::read_excel(workbook_file, sheet = "Figure_PanelB_Lipid_Top15"))
  }
}

addWorksheet(wb, "Outcome_color_key")
writeData(wb, "Outcome_color_key", data.frame(outcome = names(pal), color = unname(pal), stringsAsFactors = FALSE))

saveWorkbook(wb, file.path(outdir, "Supplementary_Mediation_bacteria_lipid_to_GERD_to_psychiatric_outcomes.xlsx"), overwrite = TRUE)

# -----------------------------
# Readme
# -----------------------------
readme <- c(
  "Supplementary mediation package created successfully.",
  "",
  paste0("Output folder: ", outdir),
  paste0("Gut source: ", gut_file),
  paste0("Lipid source: ", lipid_file),
  if (file.exists(codebook_file)) paste0("Codebook: ", codebook_file) else "Codebook: not used",
  "",
  "Saved files include:",
  "- Supplementary_Mediation_bacteria_lipid_to_GERD_to_psychiatric_outcomes.xlsx",
  "- Supplementary_Figure_Gut_page_XX.png / .pdf",
  "- Supplementary_Figure_Lipid_page_XX.png / .pdf",
  "- plot_data_gut_full.csv",
  "- plot_data_lipid_full.csv",
  "",
  "First gut page and first lipid page were also printed to the RStudio Plots pane.",
  "The row-level exposure names come from exposure_X in the full mediation CSV files."
)
writeLines(readme, con = file.path(outdir, "README_saved_paths.txt"))

message("Done. Files saved to: ", outdir)
