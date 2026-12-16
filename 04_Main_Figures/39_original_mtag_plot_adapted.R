# Path-safe adaptation of the original Figure 5a-c plotting script.
# Source: 09_Documentation/Historical_R/011_fig5_mtag_plot.R (unchanged).
# Original plotting logic, settings and data are retained. The adaptation removes
# environment clearing/package installation, uses configured input paths and
# writes to a new directory. No inferred trait file is substituted.
source("02_Data_Processing/00_config.R")
run_original_figure5_plot <- function(paths = read_study_config(),
  output_dir = file.path(ensure_output_dir(paths), "figure5_original_source")) {
  pkgs <- c("data.table", "dplyr", "ggplot2", "scales", "tidyr", "patchwork", "grid")
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "), call. = FALSE)
  if (file.exists(output_dir)) stop("Output already exists; choose a fresh directory.", call. = FALSE)
  if (!dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)) stop("Cannot create output directory.", call. = FALSE)
  invisible(lapply(pkgs, library, character.only = TRUE))
  out_dir <- output_dir
## ============================================================
## Main 3 traits for article
## ============================================================
selected_config <- data.frame(
  trait = c("Depression", "Sleep disorders", "Anxiety disorders"),
  trait_abbr = c("DEP", "SLE", "ANX"),
  dataset = c("DGWAS-5560", "DGWAS-4096", "DGWAS-7100"),
  trait_label = c("trait_2", "trait_2", "trait_2"),
  panel_letter = c("a", "b", "c"),
  stringsAsFactors = FALSE
)

TRAIT_COLORS <- c(
  "Depression" = "#4A78E0",
  "Sleep disorders" = "#B13A3A",
  "Anxiety disorders" = "#3A8F2C"
)

LEAD_COL <- "#D97900"

genomewide_p <- 5e-8
suggestive_p <- 1e-5
lead_window_kb   <- 500
lead_p_threshold <- 5e-8
thin_keep_p      <- 1e-4
thin_frac_other  <- 0.08
png_dpi <- 700

## ============================================================
## Trait/method-specific annotation placement
## ============================================================
trait_ann_cfg <- list(
  "Depression" = list(
    GWAS = list(mean_x_rel = 0.08, mean_y = 14.25, legend_x_rel = 0.78, lead_y = 13.95, p1_y = 12.70, p2_y = 11.50),
    MTAG = list(mean_x_rel = 0.08, mean_y = 14.25, legend_x_rel = 0.77, lead_y = 13.95, p1_y = 12.70, p2_y = 11.50)
  ),
  "Sleep disorders" = list(
    GWAS = list(mean_x_rel = 0.08, mean_y = 14.25, legend_x_rel = 0.79, lead_y = 13.95, p1_y = 12.70, p2_y = 11.50),
    MTAG = list(mean_x_rel = 0.08, mean_y = 14.25, legend_x_rel = 0.58, lead_y = 13.85, p1_y = 12.60, p2_y = 11.40)
  ),
  "Anxiety disorders" = list(
    GWAS = list(mean_x_rel = 0.08, mean_y = 14.25, legend_x_rel = 0.79, lead_y = 13.95, p1_y = 12.70, p2_y = 11.50),
    MTAG = list(mean_x_rel = 0.05, mean_y = 14.25, legend_x_rel = 0.69, lead_y = 13.90, p1_y = 12.60, p2_y = 11.40)
  )
)

legend_line_len_rel <- 0.030
legend_text_gap_rel <- 0.010
lead_text_gap_rel   <- 0.018

## ============================================================
## Helpers
## ============================================================
shade2 <- function(base_hex) {
  list(
    dark  = scales::muted(base_hex, l = 35, c = 70),
    light = scales::muted(base_hex, l = 78, c = 40)
  )
}

safe_logp <- function(p) {
  p <- as.numeric(p)
  p[!is.finite(p) | is.na(p)] <- NA_real_
  p <- pmax(p, .Machine$double.xmin)
  -log10(p)
}

z_to_p <- function(z) {
  z <- as.numeric(z)
  logp <- log(2) + pnorm(-abs(z), log.p = TRUE)
  p <- exp(logp)
  p[!is.finite(z) | is.na(z)] <- NA_real_
  p[p == 0] <- .Machine$double.xmin
  p
}

mean_chisq <- function(z) {
  z <- as.numeric(z)
  z <- z[is.finite(z) & !is.na(z)]
  if (length(z) == 0) return(NA_real_)
  mean(z^2, na.rm = TRUE)
}

apply_plot_qc <- function(df) {
  df %>%
    dplyr::filter(
      !is.na(snpid),
      !duplicated(snpid),
      is.finite(as.numeric(chr)),
      is.finite(as.numeric(bpos)),
      is.finite(as.numeric(z)),
      is.finite(as.numeric(mtag_z)),
      is.finite(as.numeric(mtag_pval))
    ) %>%
    dplyr::mutate(
      chr = as.integer(chr),
      bpos = as.numeric(bpos),
      z = as.numeric(z),
      mtag_z = as.numeric(mtag_z),
      mtag_pval = as.numeric(mtag_pval)
    ) %>%
    dplyr::filter(chr >= 1, chr <= 22, bpos > 0, mtag_pval > 0, mtag_pval <= 1)
}

thin_background <- function(d, p_col = "p", keep_p = 1e-4, frac_other = 0.08, seed = 1) {
  set.seed(seed)
  d <- d %>% dplyr::mutate(.p_tmp = .data[[p_col]])
  strong <- d %>% dplyr::filter(!is.na(.p_tmp) & .p_tmp <= keep_p)
  other  <- d %>% dplyr::filter(is.na(.p_tmp) | .p_tmp > keep_p)
  if (nrow(other) > 0 && frac_other < 1) {
    other <- other %>% dplyr::slice_sample(prop = frac_other)
  }
  dplyr::bind_rows(strong, other) %>% dplyr::select(-.p_tmp)
}

add_cumpos <- function(d) {
  chr_info <- d %>%
    dplyr::group_by(chr) %>%
    dplyr::summarise(chr_len = max(bp, na.rm = TRUE), .groups = "drop") %>%
    dplyr::arrange(chr) %>%
    dplyr::mutate(
      chr_start = dplyr::lag(cumsum(chr_len), default = 0),
      center = chr_start + chr_len / 2
    )

  d2 <- d %>%
    dplyr::left_join(chr_info, by = "chr") %>%
    dplyr::mutate(
      bp_cum = bp + chr_start,
      chr_parity = chr %% 2
    )

  list(d = d2, axis_df = chr_info)
}

pick_lead_snps_distance_prune <- function(d, p_col = "p", window_kb = 500, p_thresh = 5e-8) {
  dd <- d %>%
    dplyr::filter(!is.na(.data[[p_col]]), .data[[p_col]] <= p_thresh) %>%
    dplyr::arrange(.data[[p_col]])

  if (nrow(dd) == 0) return(dd[0, , drop = FALSE])

  win_bp <- window_kb * 1000L
  lead <- dd[0, , drop = FALSE]

  while (nrow(dd) > 0) {
    top <- dd[1, , drop = FALSE]
    lead <- dplyr::bind_rows(lead, top)
    chr0 <- top$chr[1]
    bp0  <- top$bp[1]
    dd <- dd %>% dplyr::filter(!(chr == chr0 & abs(bp - bp0) <= win_bp))
  }

  lead
}

make_chr_labels <- function(chr_vec, stagger_from = 16) {
  labs <- as.character(chr_vec)
  idx  <- which(chr_vec >= stagger_from)
  if (length(idx) > 0) {
    idx_lower <- idx[seq(1, length(idx), by = 2)]
    labs[idx_lower] <- paste0("\n", labs[idx_lower])
  }
  labs
}

theme_mtag_example <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = base_size + 2, margin = margin(b = 6)),
      axis.title = element_text(size = base_size + 1),
      axis.text = element_text(size = base_size - 1, color = "black"),
      axis.text.x = element_text(size = 8, lineheight = 0.9, margin = margin(t = 5)),
      legend.position = "none",
      panel.spacing.x = unit(1.2, "lines"),
      plot.margin = margin(16, 22, 26, 22),
      plot.tag = element_text(face = "bold", size = 14),
      plot.tag.position = c(0.01, 0.99),
      plot.title.position = "plot",
      plot.title = element_text(hjust = 1, size = 12, face = "plain", margin = margin(b = 4))
    )
}

save_png_pdf <- function(filename_base, plot_obj, width, height) {
  ggsave(
    paste0(filename_base, ".png"),
    plot = plot_obj,
    width = width,
    height = height,
    dpi = png_dpi,
    bg = "white"
  )
  ggsave(
    paste0(filename_base, ".pdf"),
    plot = plot_obj,
    width = width,
    height = height,
    bg = "white",
    device = cairo_pdf
  )
}

build_ann_row <- function(method, trait_display_name, mean_val, lead_n, x_min, x_span) {
  cfg <- trait_ann_cfg[[trait_display_name]][[method]]

  legend_x <- x_min + cfg$legend_x_rel * x_span
  mean_x   <- x_min + cfg$mean_x_rel   * x_span

  data.frame(
    method      = factor(method, levels = c("GWAS", "MTAG")),
    mean_x      = mean_x,
    mean_y      = cfg$mean_y,
    mean_label  = sprintf("Mean \u03C7\u00B2 = %.2f", mean_val),

    lead_x      = legend_x,
    lead_y      = cfg$lead_y,
    lead_text_x = legend_x + lead_text_gap_rel * x_span,
    lead_label  = sprintf("Lead SNPs (%s total)", format(lead_n, big.mark = ",")),

    p1_x0       = legend_x,
    p1_x1       = legend_x + legend_line_len_rel * x_span,
    p1_text_x   = legend_x + (legend_line_len_rel + legend_text_gap_rel) * x_span,
    p1_y        = cfg$p1_y,
    p1_label    = "P value = 5 \u00D7 10^-8",

    p2_x0       = legend_x,
    p2_x1       = legend_x + legend_line_len_rel * x_span,
    p2_text_x   = legend_x + (legend_line_len_rel + legend_text_gap_rel) * x_span,
    p2_y        = cfg$p2_y,
    p2_label    = "P value = 10^-5",
    stringsAsFactors = FALSE
  )
}

## ============================================================
## Main plotting function
## ============================================================
plot_manhattan_pair_example_style <- function(df, trait_display_name, trait_abbr, panel_letter) {
  base <- unname(TRAIT_COLORS[trait_display_name])
  sh <- shade2(base)

  d <- df %>%
    dplyr::transmute(
      snpid  = as.character(snpid),
      chr    = as.integer(chr),
      bp     = as.numeric(bpos),
      z      = as.numeric(z),
      mtag_z = as.numeric(mtag_z),
      p_gwas = z_to_p(z),
      p_mtag = as.numeric(mtag_pval)
    ) %>%
    dplyr::filter(!is.na(chr), chr >= 1, chr <= 22, !is.na(bp), bp > 0)

  long <- d %>%
    dplyr::mutate(
      logp_gwas = safe_logp(p_gwas),
      logp_mtag = safe_logp(p_mtag)
    ) %>%
    tidyr::pivot_longer(
      cols = c(p_gwas, p_mtag, logp_gwas, logp_mtag),
      names_to = c(".value", "method"),
      names_pattern = "(p|logp)_(gwas|mtag)"
    ) %>%
    dplyr::mutate(
      method = ifelse(method == "gwas", "GWAS", "MTAG"),
      method = factor(method, levels = c("GWAS", "MTAG"))
    )

  cum <- add_cumpos(long %>% dplyr::select(chr, bp) %>% dplyr::distinct())
  axis_df <- cum$axis_df

  long_full <- long %>%
    dplyr::left_join(axis_df %>% dplyr::select(chr, chr_start, center), by = "chr") %>%
    dplyr::mutate(
      bp_cum = bp + chr_start,
      chr_parity = chr %% 2
    )

  long_thin <- long_full %>%
    dplyr::group_by(method) %>%
    dplyr::group_modify(~thin_background(
      .x,
      p_col = "p",
      keep_p = thin_keep_p,
      frac_other = thin_frac_other,
      seed = 1
    )) %>%
    dplyr::ungroup()

  leads <- long_full %>%
    dplyr::group_by(method) %>%
    dplyr::group_modify(~pick_lead_snps_distance_prune(
      .x,
      p_col = "p",
      window_kb = lead_window_kb,
      p_thresh = lead_p_threshold
    )) %>%
    dplyr::ungroup()

  mean_chi_gwas <- mean_chisq(d$z)
  mean_chi_mtag <- mean_chisq(d$mtag_z)
  lead_n_gwas   <- sum(leads$method == "GWAS", na.rm = TRUE)
  lead_n_mtag   <- sum(leads$method == "MTAG", na.rm = TRUE)

  x_rng  <- range(long_full$bp_cum, na.rm = TRUE)
  x_min  <- x_rng[1]
  x_span <- diff(x_rng)

  ann <- dplyr::bind_rows(
    build_ann_row("GWAS", trait_display_name, mean_chi_gwas, lead_n_gwas, x_min, x_span),
    build_ann_row("MTAG", trait_display_name, mean_chi_mtag, lead_n_mtag, x_min, x_span)
  )

  ggplot(long_thin, aes(x = bp_cum, y = logp)) +
    geom_point(aes(color = factor(chr_parity)), size = 0.18, alpha = 0.90) +
    geom_hline(
      yintercept = -log10(genomewide_p),
      linetype = "dashed",
      linewidth = 0.5,
      color = "grey25"
    ) +
    geom_hline(
      yintercept = -log10(suggestive_p),
      linetype = "dotted",
      linewidth = 0.45,
      color = "grey35"
    ) +
    geom_point(
      data = leads,
      aes(x = bp_cum, y = logp),
      inherit.aes = FALSE,
      shape = 4,
      stroke = 0.7,
      size = 1.8,
      color = LEAD_COL
    ) +
    facet_wrap(~method, nrow = 1) +
    scale_x_continuous(
      breaks = axis_df$center,
      labels = make_chr_labels(axis_df$chr, stagger_from = 16),
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    scale_y_continuous(
      breaks = c(0, 5, 10, 15),
      expand = expansion(mult = c(0, 0.02))
    ) +
    coord_cartesian(ylim = c(0, 15), clip = "off") +
    scale_color_manual(values = c("0" = sh$dark, "1" = sh$light)) +
    labs(
      x = "Chromosome",
      y = expression(-log[10](italic(P)~value)),
      tag = panel_letter,
      title = trait_abbr
    ) +
    theme_mtag_example(11) +

    ## Mean chi^2
    geom_text(
      data = ann,
      aes(x = mean_x, y = mean_y, label = mean_label),
      inherit.aes = FALSE,
      hjust = 0,
      vjust = 1,
      size = 3.45,
      color = "black"
    ) +

    ## Lead SNP legend
    geom_point(
      data = ann,
      aes(x = lead_x, y = lead_y),
      inherit.aes = FALSE,
      shape = 4,
      stroke = 0.7,
      size = 1.5,
      color = LEAD_COL
    ) +
    geom_text(
      data = ann,
      aes(x = lead_text_x, y = lead_y, label = lead_label),
      inherit.aes = FALSE,
      hjust = 0,
      vjust = 0.5,
      size = 3.35,
      color = "black"
    ) +

    ## Dashed line key for genome-wide threshold
    geom_segment(
      data = ann,
      aes(x = p1_x0, xend = p1_x1, y = p1_y, yend = p1_y),
      inherit.aes = FALSE,
      linetype = "dashed",
      linewidth = 0.5,
      color = "grey25"
    ) +
    geom_text(
      data = ann,
      aes(x = p1_text_x, y = p1_y, label = p1_label),
      inherit.aes = FALSE,
      hjust = 0,
      vjust = 0.5,
      size = 3.15,
      color = "black"
    ) +

    ## Dotted line key for suggestive threshold
    geom_segment(
      data = ann,
      aes(x = p2_x0, xend = p2_x1, y = p2_y, yend = p2_y),
      inherit.aes = FALSE,
      linetype = "dotted",
      linewidth = 0.45,
      color = "grey35"
    ) +
    geom_text(
      data = ann,
      aes(x = p2_text_x, y = p2_y, label = p2_label),
      inherit.aes = FALSE,
      hjust = 0,
      vjust = 0.5,
      size = 3.15,
      color = "black"
    )
}

## ============================================================
## Run
## ============================================================
all_plots <- list()

for (i in seq_len(nrow(selected_config))) {
  trait_display_name <- selected_config$trait[i]
  dataset_name       <- selected_config$dataset[i]
  trait_label        <- selected_config$trait_label[i]
  trait_abbr         <- selected_config$trait_abbr[i]
  panel_letter       <- selected_config$panel_letter[i]

  trait_file <- paths$original_mtag[[dataset_name]]
  if (is.null(trait_file) || !nzchar(trait_file) || !file.exists(trait_file)) {
    warning("Original MTAG trait file not configured or not found: ", dataset_name)
    next
  }

  df_raw <- data.table::fread(trait_file, data.table = FALSE)
  df <- apply_plot_qc(df_raw)

  if (nrow(df) == 0) {
    warning("No SNPs left after QC for: ", trait_display_name)
    next
  }

  p <- plot_manhattan_pair_example_style(
    df,
    trait_display_name = trait_display_name,
    trait_abbr = trait_abbr,
    panel_letter = panel_letter
  )

  all_plots[[trait_display_name]] <- p

  safe_name <- gsub("[^A-Za-z0-9]+", "_", trait_display_name)
  save_png_pdf(
    filename_base = file.path(out_dir, paste0("MTAG_", safe_name, "_GWAS_vs_MTAG_trait_fixed")),
    plot_obj = p,
    width = 15.0,
    height = 4.45
  )
}

if (all(c("Depression", "Sleep disorders", "Anxiety disorders") %in% names(all_plots))) {
  combined_plot <- wrap_plots(
    all_plots[c("Depression", "Sleep disorders", "Anxiety disorders")],
    ncol = 1
  ) +
    plot_annotation(
      title = "Manhattan plots of GWAS and MTAG results",
      subtitle = "Selected traits: Depression, Sleep disorders, and Anxiety disorders",
      theme = theme(
        plot.title = element_text(face = "bold", size = 16, hjust = 0),
        plot.subtitle = element_text(size = 11, hjust = 0)
      )
    )

  save_png_pdf(
    filename_base = file.path(out_dir, "Figure_MTAG_Selected3_Combined_trait_fixed"),
    plot_obj = combined_plot,
    width = 15.4,
    height = 12.6
  )

} else {
  message("Combined three-trait panel not generated: original trait output(s) missing.")
}

message("Done. Trait-specific fixed MTAG figures saved in: ", out_dir)
  invisible(names(all_plots))
}
if (sys.nframe() == 0L) run_original_figure5_plot()
