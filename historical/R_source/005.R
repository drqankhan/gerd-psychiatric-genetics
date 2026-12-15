# ============================================================
# Mediation MR figure matched to OR-style MR figure
# FIX 4: use REAL exposure names from curated workbook/codebook
# ============================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(forcats)
  library(tibble)
})

# -----------------------------
# 1) Paths
# -----------------------------
mediation_root <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Initial Draft/Final Article/Mediation analysis"
mediation_workbook <- file.path(mediation_root, "Supplementary_Tables_MR_Mediation_GERD_Psych_v2.xlsx")
exposure_codebook  <- file.path(mediation_root, "Supplementary_ExposureCodebook.xlsx")
outdir             <- file.path(mediation_root, "Figures_fix4_real_exposure_names")
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

# -----------------------------
# 2) Figure settings
# -----------------------------
base_family <- "sans"
base_size   <- 12
panel_width <- 18
panelA_h    <- 9.5
panelB_h    <- 11.0
combined_h  <- 20.0
png_dpi     <- 600
show_combined <- TRUE

# Outcome abbreviations to match MR figure family
trait_abbr_map <- c(
  "DGWAS-166"  = "ANX-SC",
  "DGWAS-369"  = "ANX-AC",
  "DGWAS-7100" = "ANX",
  "DGWAS-7101" = "ANX-F41",
  "DGWAS-113"  = "DEP",
  "DGWAS-5560" = "DEP-B",
  "DGWAS-72"   = "DEP-DYS",
  "DGWAS-5561" = "MDD-ICD",
  "DGWAS-5562" = "pMDD",
  "DGWAS-6163" = "rMDD-1",
  "DGWAS-6164" = "rMDD-2",
  "DGWAS-3348" = "AMD-1",
  "DGWAS-79"   = "AMD-2",
  "DGWAS-104"  = "MOOD-1",
  "DGWAS-2591" = "MOOD-2",
  "DGWAS-120"  = "SLE-C",
  "DGWAS-4096" = "SLE",
  "DGWAS-4100" = "SMK",
  "DGWAS-1587" = "SOM",
  "DGWAS-2627" = "SUD-1",
  "DGWAS-546"  = "SUD-2"
)

outcome_color_map <- c(
  "DEP-B"   = "#D95F02",
  "SLE-C"   = "#E6AB02",
  "ANX"     = "#A6761D",
  "ANX-F41" = "#999999",
  "SMK"     = "#6A3D9A",
  "ANX-SC"  = "#1B9E77",
  "DEP"     = "#7570B3",
  "DEP-DYS" = "#E7298A",
  "MDD-ICD" = "#66A61E",
  "pMDD"    = "#A6761D",
  "rMDD-1"  = "#1B9E77",
  "rMDD-2"  = "#D95F02",
  "AMD-1"   = "#7570B3",
  "AMD-2"   = "#E6AB02",
  "MOOD-1"  = "#66A61E",
  "MOOD-2"  = "#E7298A",
  "SLE"     = "#E6AB02",
  "SOM"     = "#A6761D",
  "SUD-1"   = "#1B9E77",
  "SUD-2"   = "#7570B3"
)

# -----------------------------
# 3) Helpers
# -----------------------------
trim_to_na <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL", "null")] <- NA_character_
  x
}

is_placeholder_domain <- function(x) {
  x2 <- tolower(trimws(as.character(x)))
  x2 %in% c("gut", "lipid", "metabolism", "metabolic", "gut microbiota", "lipid/metabolic")
}

clean_exposure_label <- function(x, wrap_width = 44) {
  x <- trim_to_na(x)
  x <- gsub("_", " ", x, fixed = TRUE)
  x <- gsub("\\s+", " ", x)
  stringr::str_wrap(x, width = wrap_width)
}

lookup_outcome_abbr <- function(outcome_id, outcome_text) {
  id_hit <- unname(trait_abbr_map[as.character(outcome_id)])
  id_hit[is.na(id_hit)] <- ""
  out <- ifelse(nzchar(id_hit), id_hit, as.character(outcome_text))
  out <- gsub("Depression (broad)", "DEP-B", out, fixed = TRUE)
  out <- gsub("Sleep disorders (combined)", "SLE-C", out, fixed = TRUE)
  out <- gsub("ICD10 F40 F41 F42: any anxiety disorder", "ANX", out, fixed = TRUE)
  out <- gsub("ICD10 F41: Other anxiety disorders", "ANX-F41", out, fixed = TRUE)
  out <- gsub("Smoking dependency", "SMK", out, fixed = TRUE)
  out
}

format_p <- function(p) {
  out <- ifelse(is.na(p), "", ifelse(p < 0.001, formatC(p, format = "e", digits = 1), sprintf("%.3f", p)))
  out
}

format_beta_ci <- function(beta, se) {
  lo <- beta - 1.96 * se
  hi <- beta + 1.96 * se
  sprintf("%.3f [%.3f, %.3f]", beta, lo, hi)
}

read_panel <- function(sheet_name) {
  dat <- readxl::read_excel(mediation_workbook, sheet = sheet_name)
  cb  <- readxl::read_excel(exposure_codebook)

  names(dat) <- trimws(names(dat))
  names(cb)  <- trimws(names(cb))

  # Build codebook maps
  cb <- cb %>% mutate(
    code = trim_to_na(code),
    exposure_full = trim_to_na(exposure_full),
    gwas_id = trim_to_na(gwas_id)
  )

  code_to_full <- setNames(cb$exposure_full, cb$code)
  gwas_to_full <- setNames(cb$exposure_full, cb$gwas_id)

  dat <- dat %>% mutate(
    domain = trim_to_na(domain),
    exposure_id = trim_to_na(exposure_id),
    exposure_code = trim_to_na(exposure_code),
    mediator = trim_to_na(mediator),
    outcome_id = trim_to_na(outcome_id),
    outcome = trim_to_na(outcome)
  )

  # REAL exposure label priority:
  # 1) exposure_code from curated sheet (already contains real names in your workbook)
  # 2) codebook by code (GUTxx/LIPxx)
  # 3) codebook by gwas_id / exposure_id
  # 4) fallback to exposure_id
  dat <- dat %>% mutate(
    exposure_full_from_code = unname(code_to_full[exposure_code]),
    exposure_full_from_gwas = unname(gwas_to_full[exposure_id]),
    exposure_label_raw = dplyr::case_when(
      !is.na(exposure_code) & !is_placeholder_domain(exposure_code) ~ exposure_code,
      !is.na(exposure_full_from_code) ~ exposure_full_from_code,
      !is.na(exposure_full_from_gwas) ~ exposure_full_from_gwas,
      TRUE ~ exposure_id
    ),
    exposure_label = clean_exposure_label(exposure_label_raw),
    outcome_abbr = lookup_outcome_abbr(outcome_id, outcome),
    beta = indirect_beta_axb,
    se   = indirect_se_axb,
    ci_lo = beta - 1.96 * se,
    ci_hi = beta + 1.96 * se,
    beta_ci_label = format_beta_ci(beta, se),
    p_label = format_p(indirect_p_axb),
    mediated_label = sprintf("%.1f%%", mediation_proportion * 100)
  )

  dat
}

make_panel_plot <- function(dat, title_text, forest_xlim = NULL) {
  dat <- dat %>%
    mutate(row = rev(seq_len(n())))

  if (is.null(forest_xlim)) {
    x_pad <- max(abs(c(dat$ci_lo, dat$ci_hi)), na.rm = TRUE) * 0.12
    forest_xlim <- c(min(dat$ci_lo, na.rm = TRUE) - x_pad,
                     max(dat$ci_hi, na.rm = TRUE) + x_pad)
  }

  # Left-side table x positions
  x_exp  <- 0.02
  x_out  <- 0.50
  x_beta <- 0.76
  x_p    <- 0.89
  x_med  <- 0.98

  y_header <- max(dat$row) + 1.0
  y_line   <- max(dat$row) + 0.55

  table_plot <- ggplot(dat, aes(y = row)) +
    annotate("text", x = x_exp,  y = y_header, label = "Exposure", hjust = 0, fontface = "bold", size = 4.3, family = base_family) +
    annotate("text", x = x_out,  y = y_header, label = "Outcome", hjust = 0, fontface = "bold", size = 4.3, family = base_family) +
    annotate("text", x = x_beta, y = y_header, label = "Indirect effect beta [95% CI]", hjust = 0.5, fontface = "bold", size = 4.3, family = base_family) +
    annotate("text", x = x_p,    y = y_header, label = "P value", hjust = 0.5, fontface = "bold", size = 4.3, family = base_family) +
    annotate("text", x = x_med,  y = y_header, label = "Mediated", hjust = 0.5, fontface = "bold", size = 4.3, family = base_family) +
    annotate("segment", x = x_exp, xend = x_med, y = y_line, yend = y_line, linewidth = 0.6) +
    geom_text(aes(x = x_exp,  label = exposure_label), hjust = 0, size = 3.8, family = base_family, lineheight = 0.95) +
    geom_text(aes(x = x_out,  label = outcome_abbr, colour = outcome_abbr), hjust = 0, size = 3.8, family = base_family, fontface = "bold") +
    geom_text(aes(x = x_beta, label = beta_ci_label), hjust = 0.5, size = 3.6, family = base_family) +
    geom_text(aes(x = x_p,    label = p_label), hjust = 0.5, size = 3.6, family = base_family) +
    geom_text(aes(x = x_med,  label = mediated_label), hjust = 0.5, size = 3.8, family = base_family, fontface = "bold") +
    scale_colour_manual(values = outcome_color_map, drop = FALSE) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0.5, max(dat$row) + 1.4), clip = "off") +
    labs(title = title_text) +
    theme_void(base_family = base_family) +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0, margin = margin(b = 10)),
      plot.margin = margin(8, 12, 8, 6)
    )

  forest_plot <- ggplot(dat, aes(x = beta, y = row, colour = outcome_abbr)) +
    geom_vline(xintercept = 0, linewidth = 0.6, colour = "black") +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0, linewidth = 0.8) +
    geom_point(size = 2.8) +
    geom_text(
      data = dat %>% filter(!is.na(indirect_p_axb) & indirect_p_axb < 0.05),
      aes(x = pmin(ci_hi + 0.03 * diff(forest_xlim), forest_xlim[2]), label = "*"),
      inherit.aes = FALSE,
      y = dat$row[!is.na(dat$indirect_p_axb) & dat$indirect_p_axb < 0.05],
      colour = "red3",
      size = 5,
      fontface = "bold"
    ) +
    scale_colour_manual(values = outcome_color_map, drop = FALSE) +
    scale_x_continuous(limits = forest_xlim) +
    coord_cartesian(ylim = c(0.5, max(dat$row) + 1.4), clip = "off") +
    labs(x = "Indirect effect (beta)", y = NULL) +
    theme_classic(base_family = base_family, base_size = base_size) +
    theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      legend.position = "none",
      plot.margin = margin(30, 10, 8, 6)
    )

  table_plot + forest_plot + plot_layout(widths = c(0.76, 0.24))
}

# -----------------------------
# 4) Read data
# -----------------------------
gut_dat   <- read_panel("Figure_PanelA_Gut_Top12")
lipid_dat <- read_panel("Figure_PanelB_Lipid_Top15")

# Save plot data for checking
write.csv(gut_dat,   file.path(outdir, "plot_data_panel_A_gut_fix4.csv"), row.names = FALSE, na = "")
write.csv(lipid_dat, file.path(outdir, "plot_data_panel_B_lipid_fix4.csv"), row.names = FALSE, na = "")

# Shared x-limits within each panel only (keeps readability)
gut_xlim   <- range(c(gut_dat$ci_lo, gut_dat$ci_hi), na.rm = TRUE)
gut_pad    <- diff(gut_xlim) * 0.15
if (!is.finite(gut_pad) || gut_pad == 0) gut_pad <- 0.02
gut_xlim   <- c(gut_xlim[1] - gut_pad, gut_xlim[2] + gut_pad)

lipid_xlim <- range(c(lipid_dat$ci_lo, lipid_dat$ci_hi), na.rm = TRUE)
lipid_pad  <- diff(lipid_xlim) * 0.15
if (!is.finite(lipid_pad) || lipid_pad == 0) lipid_pad <- 0.01
lipid_xlim <- c(lipid_xlim[1] - lipid_pad, lipid_xlim[2] + lipid_pad)

# -----------------------------
# 5) Build plots
# -----------------------------
p_gut <- make_panel_plot(
  gut_dat,
  title_text = "A. Gut microbiota traits -> GERD -> psychiatric outcomes",
  forest_xlim = gut_xlim
)

p_lipid <- make_panel_plot(
  lipid_dat,
  title_text = "B. Lipid/metabolic traits -> GERD -> psychiatric outcomes",
  forest_xlim = lipid_xlim
)

combined_plot <- p_gut / p_lipid + plot_layout(heights = c(1, 1.18))

# -----------------------------
# 6) Save outputs
# -----------------------------
file_gut_png   <- file.path(outdir, "Figure_Mediation_PanelA_Gut_real_exposure_names.png")
file_gut_pdf   <- file.path(outdir, "Figure_Mediation_PanelA_Gut_real_exposure_names.pdf")
file_lip_png   <- file.path(outdir, "Figure_Mediation_PanelB_Lipid_real_exposure_names.png")
file_lip_pdf   <- file.path(outdir, "Figure_Mediation_PanelB_Lipid_real_exposure_names.pdf")
file_comb_png  <- file.path(outdir, "Figure_Mediation_Combined_real_exposure_names.png")
file_comb_pdf  <- file.path(outdir, "Figure_Mediation_Combined_real_exposure_names.pdf")
readme_file    <- file.path(outdir, "README_saved_paths.txt")

# Separate panels
png(file_gut_png, width = panel_width, height = panelA_h, units = "in", res = png_dpi)
print(p_gut)
dev.off()

ggsave(file_gut_pdf, p_gut, width = panel_width, height = panelA_h, units = "in", device = cairo_pdf)

png(file_lip_png, width = panel_width, height = panelB_h, units = "in", res = png_dpi)
print(p_lipid)
dev.off()

ggsave(file_lip_pdf, p_lipid, width = panel_width, height = panelB_h, units = "in", device = cairo_pdf)

# Combined
if (show_combined) {
  png(file_comb_png, width = panel_width, height = combined_h, units = "in", res = png_dpi)
  print(combined_plot)
  dev.off()

  ggsave(file_comb_pdf, combined_plot, width = panel_width, height = combined_h, units = "in", device = cairo_pdf)
}

# -----------------------------
# 7) Print in RStudio plot pane
# -----------------------------
print(p_gut)
print(p_lipid)
if (show_combined) print(combined_plot)

# -----------------------------
# 8) Write README
# -----------------------------
cat(
  paste0(
    "Saved folder:\n", outdir, "\n\n",
    "PNG files:\n",
    file_gut_png, "\n",
    file_lip_png, "\n",
    if (show_combined) paste0(file_comb_png, "\n") else "",
    "\nPDF files:\n",
    file_gut_pdf, "\n",
    file_lip_pdf, "\n",
    if (show_combined) paste0(file_comb_pdf, "\n") else "",
    "\nCheck data exports:\n",
    file.path(outdir, "plot_data_panel_A_gut_fix4.csv"), "\n",
    file.path(outdir, "plot_data_panel_B_lipid_fix4.csv"), "\n"
  ),
  file = readme_file
)

message("Done. Outputs saved in: ", outdir)
