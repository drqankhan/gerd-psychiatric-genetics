
# ============================================================
# UKB forest plot for nested psychiatric outcomes
# Corrected version: exact pairing of outcome + model
# ============================================================

rm(list = ls())
gc()
options(stringsAsFactors = FALSE, scipen = 999)

required_pkgs <- c("data.table", "ggplot2", "readxl")
to_install <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(to_install) > 0) install.packages(to_install)
invisible(lapply(required_pkgs, library, character.only = TRUE))

base_dir <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Final article/ICD-10 codes data/ukb_gerd_primary_outcomes_cox_outputs"

if (!dir.exists(base_dir)) stop("Output folder not found:\n", base_dir)

candidate_files <- c(
  file.path(base_dir, "04_cox_results_all_primary_outcomes.csv"),
  file.path(base_dir, "04_cox_results_all_primary_outcomes.xlsx"),
  file.path(base_dir, "04_cox_results_all_primary_outcomes.xls")
)

cox_file <- candidate_files[file.exists(candidate_files)][1]
if (is.na(cox_file)) stop("Could not find Cox results file in: ", base_dir)

read_any <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    data.table::fread(path)
  } else if (ext %in% c("xlsx", "xls")) {
    data.table::as.data.table(readxl::read_excel(path))
  } else {
    stop("Unsupported file type: ", path)
  }
}

dt <- read_any(cox_file)

needed <- c("outcome", "model", "hr", "lcl", "ucl", "p_value", "events", "n")
miss <- setdiff(needed, names(dt))
if (length(miss) > 0) {
  stop("Missing required columns in Cox results file:\n", paste(miss, collapse = ", "))
}

outcome_levels <- c(
  "Anxiety disorders",
  "MDD (ICD-10)",
  "Depression/dysthymia",
  "Depression (broad)",
  "Mood disorders",
  "Sleep disorder",
  "Somatoform disorder",
  "Substance use",
  "Any mental disorder"
)
model_levels <- c("Adjusted", "Unadjusted")

dt <- dt[outcome %in% outcome_levels & model %in% model_levels]
dt[, outcome := factor(outcome, levels = outcome_levels)]
dt[, model := factor(model, levels = model_levels)]
dt <- unique(dt, by = c("outcome", "model"))
dt <- dt[order(outcome, model)]

sig_stars <- function(p) {
  ifelse(is.na(p), "",
         ifelse(p < 0.001, "***",
                ifelse(p < 0.01, "**",
                       ifelse(p < 0.05, "*", "ns"))))
}

fmt_num <- function(x, digits = 2) sprintf(paste0("%.", digits, "f"), x)
fmt_int <- function(x) format(as.integer(round(x)), big.mark = ",", scientific = FALSE, trim = TRUE)

dt[, sig := sig_stars(as.numeric(p_value))]
dt[, hr_ci_label := paste0(fmt_num(hr), " (", fmt_num(lcl), "–", fmt_num(ucl), ")")]
dt[, events_label := fmt_int(events)]
dt[, n_label := fmt_int(n)]

n_out <- length(outcome_levels)
base_y <- rev(seq_len(n_out))
y_map <- data.table(outcome = factor(outcome_levels, levels = outcome_levels), base_y = base_y)
dt <- merge(dt, y_map, by = "outcome", all.x = TRUE, sort = FALSE)
dt[, y := ifelse(model == "Adjusted", base_y + 0.14, base_y - 0.14)]

pretty_outcome <- c(
  "Anxiety disorders" = "Anxiety disorders",
  "MDD (ICD-10)" = "Major depressive\ndisorder",
  "Depression/dysthymia" = "Depression/\ndysthymia",
  "Depression (broad)" = "Depression\n(broad)",
  "Mood disorders" = "Mood disorders",
  "Sleep disorder" = "Sleep disorder",
  "Somatoform disorder" = "Somatoform\ndisorder",
  "Substance use" = "Substance use",
  "Any mental disorder" = "Any mental\ndisorder"
)

max_ucl <- max(dt$ucl, na.rm = TRUE)
x_min <- min(0.95, min(dt$lcl, na.rm = TRUE) - 0.05)
x_plot_max <- max(2.35, max_ucl + 0.25)

x_hrci  <- x_plot_max + 0.35
x_sig   <- x_plot_max + 1.28
x_event <- x_plot_max + 1.90
x_n     <- x_plot_max + 2.60
x_max   <- x_plot_max + 3.25

cols <- c("Adjusted" = "#E64B35", "Unadjusted" = "#2C7FB8")

p <- ggplot(dt, aes(x = hr, y = y, color = model)) +
  geom_vline(xintercept = 1, linetype = "solid", linewidth = 0.4, color = "grey35") +
  geom_errorbarh(aes(xmin = lcl, xmax = ucl), height = 0, linewidth = 0.8) +
  geom_point(size = 2.8) +
  geom_text(data = dt, aes(x = x_hrci,  y = y, label = hr_ci_label), inherit.aes = FALSE, color = "black", hjust = 0, size = 4.2) +
  geom_text(data = dt, aes(x = x_sig,   y = y, label = sig),         inherit.aes = FALSE, color = "black", hjust = 0.5, size = 4.2) +
  geom_text(data = dt, aes(x = x_event, y = y, label = events_label), inherit.aes = FALSE, color = "black", hjust = 0.5, size = 4.2) +
  geom_text(data = dt, aes(x = x_n,     y = y, label = n_label),      inherit.aes = FALSE, color = "black", hjust = 0.5, size = 4.2) +
  annotate("text", x = x_hrci,  y = max(base_y) + 0.80, label = "HR (95% CI)", hjust = 0,   size = 5, fontface = "bold") +
  annotate("text", x = x_sig,   y = max(base_y) + 0.80, label = "Sig.",       hjust = 0.5, size = 5, fontface = "bold") +
  annotate("text", x = x_event, y = max(base_y) + 0.80, label = "Events",     hjust = 0.5, size = 5, fontface = "bold") +
  annotate("text", x = x_n,     y = max(base_y) + 0.80, label = "N",          hjust = 0.5, size = 5, fontface = "bold") +
  scale_y_continuous(
    breaks = base_y,
    labels = pretty_outcome[outcome_levels],
    expand = expansion(mult = c(0.05, 0.12))
  ) +
  scale_x_continuous(
    limits = c(x_min, x_max),
    breaks = c(1.0, 1.25, 1.5, 1.75, 2.0, 2.25),
    expand = c(0, 0)
  ) +
  scale_color_manual(values = cols, breaks = c("Adjusted", "Unadjusted")) +
  coord_cartesian(clip = "off") +
  labs(x = "Hazard ratio", y = NULL, color = NULL) +
  theme_minimal(base_size = 15) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "grey85", linewidth = 0.5),
    axis.text.y = element_text(size = 16, color = "black"),
    axis.text.x = element_text(size = 14, color = "black"),
    axis.title.x = element_text(size = 16, color = "black"),
    legend.position = c(0.13, 0.96),
    legend.justification = c(0, 1),
    legend.direction = "horizontal",
    legend.text = element_text(size = 13),
    plot.margin = margin(t = 25, r = 50, b = 85, l = 20),
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    axis.line.y = element_line(color = "black", linewidth = 0.5),
    text = element_text(color = "black")
  ) +
  annotate(
    "text",
    x = x_min, y = min(base_y) - 0.95,
    hjust = 0, vjust = 1, size = 4.3, color = "black",
    label = paste(
      "Adjusted models include sex, age at baseline, BMI, smoking status, alcohol status, ethnicity, qualification, and Townsend index.",
      "Sig.: *** P<0.001, ** P<0.01, * P<0.05, ns = not significant.",
      "MDD, depression/dysthymia, depression (broad), and mood disorders are nested, complementary outcomes of increasing diagnostic breadth.",
      sep = "\n"
    )
  )

print(p)

out_dir <- file.path(base_dir, "forest_plots_article_style")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

plot_data <- as.data.table(dt)[, .(
  outcome = as.character(outcome),
  model = as.character(model),
  hr, lcl, ucl, sig, events, n, hr_ci_label
)]
fwrite(plot_data, file.path(out_dir, "forest_plot_nested_publication_ready_v2_data.csv"))

ggsave(file.path(out_dir, "forest_plot_nested_publication_ready_v2_fixed.png"),
       plot = p, width = 14, height = 11, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "forest_plot_nested_publication_ready_v2_fixed.pdf"),
       plot = p, width = 14, height = 11, bg = "white")
if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(file.path(out_dir, "forest_plot_nested_publication_ready_v2_fixed.svg"),
         plot = p, width = 14, height = 11, bg = "white")
}

cat("Forest plot completed.\n")
cat("Outputs saved to: ", out_dir, "\n", sep = "")
