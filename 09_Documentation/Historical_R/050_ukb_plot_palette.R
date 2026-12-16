# ============================================================
# UKB forest plot for primary psychiatric outcomes
# Reads Cox results from CSV or Excel (.xlsx/.xls)
# Shows BOTH unadjusted and adjusted HRs
# Uses significance stars instead of raw p-values
# Prints plot in RStudio and saves PNG/PDF/SVG
# ============================================================

rm(list = ls())
gc()
options(stringsAsFactors = FALSE, scipen = 999)

# ----------------------------
# 1) Packages
# ----------------------------
required_pkgs <- c("ggplot2", "data.table", "readxl")
installed <- rownames(installed.packages())
to_install <- setdiff(required_pkgs, installed)
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)

library(ggplot2)
library(data.table)
library(readxl)

# Optional SVG export
has_svglite <- requireNamespace("svglite", quietly = TRUE)

# ----------------------------
# 2) Paths
# ----------------------------
base_dir <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Final article/ICD-10 codes data/ukb_gerd_primary_outcomes_cox_outputs"
out_dir  <- file.path(base_dir, "forest_plots_article_style")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ----------------------------
# 3) Helper: find file by stem and extension
# ----------------------------
find_existing_file <- function(dir_path, stem) {
  candidates <- c(
    file.path(dir_path, paste0(stem, ".csv")),
    file.path(dir_path, paste0(stem, ".xlsx")),
    file.path(dir_path, paste0(stem, ".xls"))
  )
  existing <- candidates[file.exists(candidates)]
  if (length(existing) == 0) return(NA_character_)
  existing[1]
}

# ----------------------------
# 4) Read Cox results
# ----------------------------
cox_file <- find_existing_file(base_dir, "04_cox_results_all_primary_outcomes")

if (is.na(cox_file)) {
  stop("Could not find Cox results file (csv/xlsx/xls) in: ", base_dir)
}

message("Reading Cox results from: ", cox_file)

ext <- tolower(tools::file_ext(cox_file))
if (ext == "csv") {
  cox <- as.data.table(fread(cox_file))
} else if (ext %in% c("xlsx", "xls")) {
  cox <- as.data.table(read_excel(cox_file))
} else {
  stop("Unsupported file type: ", ext)
}

# ----------------------------
# 5) Basic checks and cleanup
# ----------------------------
names(cox) <- trimws(names(cox))

required_cols <- c("outcome", "model", "hr", "lcl", "ucl", "p_value", "events", "n")
missing_cols <- setdiff(required_cols, names(cox))
if (length(missing_cols) > 0) {
  stop("Missing required columns in Cox results file: ",
       paste(missing_cols, collapse = ", "))
}

# Keep only two model types
cox <- cox[model %in% c("Unadjusted", "Adjusted")]

# Preferred outcome order
outcome_order <- c(
  "Anxiety disorders",
  "MDD (ICD-10)",
  "Mood disorders",
  "Sleep disorder",
  "Somatoform disorder",
  "Substance use",
  "Any mental disorder"
)

cox <- cox[outcome %in% outcome_order]
cox[, outcome := factor(outcome, levels = rev(outcome_order))]
cox[, model := factor(model, levels = c("Unadjusted", "Adjusted"))]

# Significance stars
cox[, p_stars := fifelse(p_value < 0.001, "***",
                  fifelse(p_value < 0.01, "**",
                  fifelse(p_value < 0.05, "*", "ns")))]

# Text labels
cox[, hr_ci_label := sprintf("%.2f (%.2f–%.2f)", hr, lcl, ucl)]
cox[, events_n_label := format(events, big.mark = ",", scientific = FALSE)]
cox[, events_n_label := paste0(events_n_label, "/", format(n, big.mark = ",", scientific = FALSE))]

# numeric y position for dodging text
cox[, y_num := as.numeric(outcome)]
cox[model == "Unadjusted", y_plot := y_num + 0.16]
cox[model == "Adjusted",   y_plot := y_num - 0.16]

# x limits
x_min <- min(0.95, min(cox$lcl, na.rm = TRUE) - 0.08)
x_max <- max(2.35, max(cox$ucl, na.rm = TRUE) + 0.10)

# text columns positions
x_hr    <- x_max + 0.85
x_p     <- x_max + 1.55
x_event <- x_max + 2.25

# article-like colors
pal <- c(
  "Unadjusted" = "#2C7FB8",
  "Adjusted"   = "#E64B35"
)

# ----------------------------
# 6) Plot
# ----------------------------
p <- ggplot(cox, aes(x = hr, y = outcome, color = model)) +
  geom_vline(xintercept = 1, linetype = "solid", linewidth = 0.5, color = "grey50") +
  geom_errorbarh(aes(xmin = lcl, xmax = ucl),
                 height = 0, linewidth = 0.9,
                 position = position_dodge(width = 0.45)) +
  geom_point(size = 3.2, position = position_dodge(width = 0.45)) +
  geom_text(aes(x = x_hr, y = y_plot, label = hr_ci_label),
            inherit.aes = FALSE, color = "black", size = 4, hjust = 0) +
  geom_text(aes(x = x_p, y = y_plot, label = p_stars),
            inherit.aes = FALSE, color = "black", size = 4.4, hjust = 0) +
  geom_text(aes(x = x_event, y = y_plot, label = events_n_label),
            inherit.aes = FALSE, color = "black", size = 4, hjust = 0) +
  annotate("text", x = x_hr, y = length(outcome_order) + 0.8,
           label = "HR (95% CI)", fontface = "bold", hjust = 0, size = 4.7) +
  annotate("text", x = x_p, y = length(outcome_order) + 0.8,
           label = "P", fontface = "bold", hjust = 0, size = 4.7) +
  annotate("text", x = x_event, y = length(outcome_order) + 0.8,
           label = "Events/N", fontface = "bold", hjust = 0, size = 4.7) +
  scale_color_manual(values = pal) +
  scale_x_continuous(
    name = "Hazard ratio",
    limits = c(x_min, x_event + 1.0),
    breaks = c(1.0, 1.25, 1.5, 1.75, 2.0, 2.25)
  ) +
  labs(
    title = "UK Biobank: GERD and incident psychiatric outcomes",
    subtitle = "Unadjusted and adjusted Cox hazard ratios",
    y = NULL,
    color = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 18, hjust = 0),
    plot.subtitle = element_text(size = 12.5, hjust = 0, margin = margin(b = 10)),
    axis.text.y = element_text(size = 12.5),
    axis.text.x = element_text(size = 11.5),
    axis.title.x = element_text(size = 15),
    legend.position = c(0.13, 0.08),
    legend.direction = "horizontal",
    legend.title = element_blank(),
    legend.text = element_text(size = 11.5),
    panel.grid.major.x = element_line(color = "grey88", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    plot.margin = margin(20, 220, 20, 20)
  ) +
  coord_cartesian(clip = "off")

print(p)

# ----------------------------
# 7) Save outputs
# ----------------------------
png_file <- file.path(out_dir, "forest_plot_primary_outcomes_both_models.png")
pdf_file <- file.path(out_dir, "forest_plot_primary_outcomes_both_models.pdf")
svg_file <- file.path(out_dir, "forest_plot_primary_outcomes_both_models.svg")
csv_file <- file.path(out_dir, "forest_plot_primary_outcomes_both_models_data.csv")

ggsave(filename = png_file, plot = p, width = 15, height = 8.5, dpi = 600, bg = "white")
ggsave(filename = pdf_file, plot = p, width = 15, height = 8.5, bg = "white")

if (has_svglite) {
  ggsave(filename = svg_file, plot = p, width = 15, height = 8.5, bg = "white", device = svglite::svglite)
}

fwrite(cox, csv_file)

cat("\nForest plot completed.\n")
cat("Read from: ", cox_file, "\n", sep = "")
cat("Saved to: ", out_dir, "\n", sep = "")
