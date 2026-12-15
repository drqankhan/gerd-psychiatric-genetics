Sys.setenv(LANGUAGE = "en")

rm(list = ls())
options(stringsAsFactors = FALSE)

pkgs <- c(
  "data.table", "dplyr", "ggplot2", "scales", "tidyr",
  "openxlsx", "grid", "stringr"
)
to_install <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)
invisible(lapply(pkgs, library, character.only = TRUE))

## ============================================================
## Paths
## ============================================================
base_dir <- "X:/application/dis-dis/mtag/data/result"
out_dir  <- file.path(base_dir, "_figures_article_supplementary_manhattan")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ============================================================
## Main figures already used in article (exclude from supplementary)
## If you also want to exclude GERD, add "DGWAS-5694" here.
## ============================================================
main_trait_ids <- c("DGWAS-7100", "DGWAS-5560", "DGWAS-4096")

## ============================================================
## Exact abbreviations and trait names
## ============================================================
trait_abbr_map <- c(
  "DGWAS-5694" = "GERD",
  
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

trait_name_map <- c(
  "DGWAS-5694" = "GERD",
  
  "DGWAS-166"  = "Anxiety disorders — stricter controls",
  "DGWAS-369"  = "Anxiety disorders — all cases",
  "DGWAS-7100" = "Anxiety disorders — ICD10 F40–F42",
  "DGWAS-7101" = "Anxiety disorders — ICD10 F41",
  
  "DGWAS-113"  = "Depression",
  "DGWAS-5560" = "Depression — broad",
  "DGWAS-72"   = "Depression or dysthymia",
  "DGWAS-5561" = "Major depressive disorder — ICD10 coded",
  "DGWAS-5562" = "Major depressive disorder — probable",
  "DGWAS-6163" = "Recurrent major depression",
  "DGWAS-6164" = "Recurrent major depression",
  
  "DGWAS-3348" = "Any mental disorder",
  "DGWAS-79"   = "Any mental disorder",
  
  "DGWAS-104"  = "Mood disorders — affective",
  "DGWAS-2591" = "Mood disorders — affective",
  
  "DGWAS-120"  = "Sleep disorders — combined",
  "DGWAS-4096" = "Sleep disorders — combined",
  
  "DGWAS-4100" = "Smoking dependency",
  "DGWAS-1587" = "Somatoform disorder",
  "DGWAS-2627" = "Substance use — excluding alcohol",
  "DGWAS-546"  = "Substance use — excluding alcohol"
)

## ============================================================
## Plot settings
## ============================================================
LEAD_COL <- "#D97900"

genomewide_p <- 5e-8
suggestive_p <- 1e-5
lead_window_kb   <- 500
lead_p_threshold <- 5e-8
thin_keep_p      <- 1e-4
thin_frac_other  <- 0.08
png_dpi <- 700

## More headroom to avoid text overlapping with SNP peaks
y_headroom_min     <- 22
annotation_top_gap <- 1.0
annotation_row_gap <- 1.45

## Horizontal placement inside each facet
mean_x_rel          <- 0.07
legend_x_rel        <- 0.58
legend_line_len_rel <- 0.030
legend_text_gap_rel <- 0.010
lead_text_gap_rel   <- 0.018

## Optional trait-specific horizontal overrides if needed
## Example:
## supp_ann_overrides <- list(
##   "DGWAS-120" = list(mean_x_rel = 0.07, legend_x_rel = 0.52)
## )
supp_ann_overrides <- list()

## ============================================================
## Color helpers
## ============================================================
infer_base_color <- function(dataset_id, trait_name) {
  nm <- tolower(trait_name)
  
  if (grepl("gerd", nm)) return("#6E6E6E")
  if (grepl("anxiety", nm)) return("#3A8F2C")
  if (grepl("sleep", nm)) return("#B13A3A")
  if (grepl("depression|major depressive|dysthymia", nm)) return("#4A78E0")
  if (grepl("mood", nm)) return("#7A68A6")
  if (grepl("mental disorder", nm)) return("#8A5A44")
  if (grepl("smoking", nm)) return("#C46A00")
  if (grepl("somatoform", nm)) return("#008B8B")
  if (grepl("substance", nm)) return("#7A4E00")
  
  fallback_cols <- c(
    "#4A78E0", "#B13A3A", "#3A8F2C", "#7A68A6",
    "#8A5A44", "#C46A00", "#008B8B", "#7A4E00", "#6E6E6E"
  )
  fallback_cols[(sum(utf8ToInt(dataset_id)) %% length(fallback_cols)) + 1]
}

shade2 <- function(base_hex) {
  list(
    dark  = scales::muted(base_hex, l = 35, c = 70),
    light = scales::muted(base_hex, l = 78, c = 40)
  )
}

## ============================================================
## Core helpers
## ============================================================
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

get_y_top <- function(long_full) {
  data_top <- suppressWarnings(max(long_full$logp, na.rm = TRUE))
  max(y_headroom_min, ceiling(data_top + 5.5))
}

get_y_breaks <- function(y_top) {
  br <- pretty(c(0, y_top), n = 5)
  br[br >= 0 & br <= y_top]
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

build_ann_row <- function(dataset_id, method, mean_val, lead_n, x_min, x_span, y_top) {
  mean_y <- y_top - annotation_top_gap
  lead_y <- mean_y - annotation_row_gap
  p1_y   <- lead_y - annotation_row_gap
  p2_y   <- p1_y - annotation_row_gap
  
  mean_x_rel_use   <- mean_x_rel
  legend_x_rel_use <- legend_x_rel
  
  if (dataset_id %in% names(supp_ann_overrides)) {
    ov <- supp_ann_overrides[[dataset_id]]
    if (!is.null(ov$mean_x_rel))   mean_x_rel_use   <- ov$mean_x_rel
    if (!is.null(ov$legend_x_rel)) legend_x_rel_use <- ov$legend_x_rel
  }
  
  legend_x <- x_min + legend_x_rel_use * x_span
  mean_x   <- x_min + mean_x_rel_use   * x_span
  
  data.frame(
    method      = factor(method, levels = c("GWAS", "MTAG")),
    
    mean_x      = mean_x,
    mean_y      = mean_y,
    mean_label  = sprintf("Mean \u03C7\u00B2 = %.2f", mean_val),
    
    lead_x      = legend_x,
    lead_y      = lead_y,
    lead_text_x = legend_x + lead_text_gap_rel * x_span,
    lead_label  = sprintf("Lead SNPs (%s total)", format(lead_n, big.mark = ",")),
    
    p1_x0       = legend_x,
    p1_x1       = legend_x + legend_line_len_rel * x_span,
    p1_text_x   = legend_x + (legend_line_len_rel + legend_text_gap_rel) * x_span,
    p1_y        = p1_y,
    p1_label    = "P value = 5 \u00D7 10^-8",
    
    p2_x0       = legend_x,
    p2_x1       = legend_x + legend_line_len_rel * x_span,
    p2_text_x   = legend_x + (legend_line_len_rel + legend_text_gap_rel) * x_span,
    p2_y        = p2_y,
    p2_label    = "P value = 10^-5",
    stringsAsFactors = FALSE
  )
}

guess_trait_name <- function(dataset_id) {
  if (dataset_id %in% names(trait_name_map)) {
    return(unname(trait_name_map[dataset_id]))
  }
  dataset_id
}

guess_trait_abbr <- function(dataset_id) {
  if (dataset_id %in% names(trait_abbr_map)) {
    return(unname(trait_abbr_map[dataset_id]))
  }
  dataset_id
}

## ============================================================
## Plot function
## ============================================================
plot_manhattan_pair_example_style <- function(df, dataset_id, trait_display_name, trait_abbr) {
  base <- infer_base_color(dataset_id, trait_display_name)
  sh   <- shade2(base)
  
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
  y_top  <- get_y_top(long_full)
  
  ann <- dplyr::bind_rows(
    build_ann_row(dataset_id, "GWAS", mean_chi_gwas, lead_n_gwas, x_min, x_span, y_top),
    build_ann_row(dataset_id, "MTAG", mean_chi_mtag, lead_n_mtag, x_min, x_span, y_top)
  )
  
  p <- ggplot(long_thin, aes(x = bp_cum, y = logp)) +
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
      breaks = get_y_breaks(y_top),
      expand = expansion(mult = c(0, 0.01))
    ) +
    coord_cartesian(ylim = c(0, y_top), clip = "off") +
    scale_color_manual(values = c("0" = sh$dark, "1" = sh$light)) +
    labs(
      x = "Chromosome",
      y = expression(-log[10](italic(P)~value)),
      title = trait_abbr
    ) +
    theme_mtag_example(11) +
    
    geom_text(
      data = ann,
      aes(x = mean_x, y = mean_y, label = mean_label),
      inherit.aes = FALSE,
      hjust = 0,
      vjust = 1,
      size = 3.45,
      color = "black"
    ) +
    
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
  
  list(
    plot = p,
    y_top = y_top,
    means = c(GWAS = mean_chi_gwas, MTAG = mean_chi_mtag),
    lead_counts = c(GWAS = lead_n_gwas, MTAG = lead_n_mtag),
    leads = leads
  )
}

## ============================================================
## Discover supplementary files
## ============================================================
all_trait_files <- list.files(
  base_dir,
  pattern = "^DGWAS-[0-9]+_trait_2\\.txt$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(all_trait_files) == 0) {
  stop("No trait_2 result files were found under: ", base_dir)
}

supp_index <- data.frame(
  file = all_trait_files,
  dataset_id = sub("_trait_2\\.txt$", "", basename(all_trait_files)),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(!dataset_id %in% main_trait_ids) %>%
  dplyr::arrange(dataset_id)

if (nrow(supp_index) == 0) {
  stop("No supplementary trait files found after excluding main traits.")
}

## ============================================================
## Check output directory writable
## ============================================================
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(out_dir)) {
  stop("Could not create output directory: ", out_dir)
}

test_file <- file.path(out_dir, ".__write_test.tmp")
write_ok <- tryCatch({
  file.create(test_file)
  unlink(test_file)
  TRUE
}, error = function(e) FALSE, warning = function(w) FALSE)

if (!write_ok) {
  stop(
    "Cannot write to output directory: ", out_dir,
    "\nClose any open PDF/Excel files in this folder and check write permission on X: drive."
  )
}

## ============================================================
## Run supplementary figures
## ============================================================
all_supp_plots <- list()
summary_rows <- list()
lead_rows <- list()

for (i in seq_len(nrow(supp_index))) {
  dataset_id <- supp_index$dataset_id[i]
  trait_file <- supp_index$file[i]
  
  message("Processing: ", dataset_id)
  
  df_raw <- tryCatch(
    data.table::fread(trait_file, data.table = FALSE),
    error = function(e) {
      warning("Could not read file: ", trait_file, " ; ", e$message)
      NULL
    }
  )
  if (is.null(df_raw)) next
  
  df <- apply_plot_qc(df_raw)
  if (nrow(df) == 0) {
    warning("No SNPs left after QC for: ", dataset_id)
    next
  }
  
  trait_name <- guess_trait_name(dataset_id)
  trait_abbr <- guess_trait_abbr(dataset_id)
  
  res <- plot_manhattan_pair_example_style(
    df = df,
    dataset_id = dataset_id,
    trait_display_name = trait_name,
    trait_abbr = trait_abbr
  )
  
  all_supp_plots[[dataset_id]] <- res$plot
  
  file_stub <- paste0(
    "Supplementary_MTAG_",
    gsub("[^A-Za-z0-9_-]+", "_", dataset_id),
    "_",
    gsub("[^A-Za-z0-9_-]+", "_", trait_abbr)
  )
  
  save_png_pdf(
    filename_base = file.path(out_dir, file_stub),
    plot_obj = res$plot,
    width = 15.0,
    height = 4.45
  )
  
  summary_rows[[dataset_id]] <- data.frame(
    dataset_id       = dataset_id,
    trait_abbr       = trait_abbr,
    trait_name       = trait_name,
    input_file       = trait_file,
    n_snps_after_qc  = nrow(df),
    mean_chi2_gwas   = round(res$means["GWAS"], 4),
    mean_chi2_mtag   = round(res$means["MTAG"], 4),
    lead_snps_gwas   = unname(res$lead_counts["GWAS"]),
    lead_snps_mtag   = unname(res$lead_counts["MTAG"]),
    y_axis_top       = res$y_top,
    figure_png       = paste0(file_stub, ".png"),
    figure_pdf       = paste0(file_stub, ".pdf"),
    stringsAsFactors = FALSE
  )
  
  if (nrow(res$leads) > 0) {
    lead_rows[[dataset_id]] <- res$leads %>%
      dplyr::mutate(
        dataset_id = dataset_id,
        trait_abbr = trait_abbr,
        trait_name = trait_name
      ) %>%
      dplyr::select(
        dataset_id, trait_abbr, trait_name, method,
        snpid, chr, bp, p, logp, bp_cum
      ) %>%
      dplyr::arrange(method, p)
  }
}

if (length(summary_rows) == 0) {
  stop("No supplementary figures were created successfully.")
}

summary_df <- dplyr::bind_rows(summary_rows)
lead_df <- if (length(lead_rows) > 0) dplyr::bind_rows(lead_rows) else data.frame()

## ============================================================
## Save multi-page supplementary PDF safely
## ============================================================
if (length(all_supp_plots) > 0) {
  supp_pdf <- file.path(out_dir, "Supplementary_MTAG_All_Figures.pdf")
  
  if (file.exists(supp_pdf)) {
    try(unlink(supp_pdf, force = TRUE), silent = TRUE)
  }
  
  if (file.exists(supp_pdf)) {
    stop(
      "Cannot overwrite combined supplementary PDF because it is open or locked:\n",
      supp_pdf,
      "\nClose the file in Adobe/Edge and run again."
    )
  }
  
  grDevices::graphics.off()
  
  pdf_ok <- tryCatch({
    grDevices::cairo_pdf(
      filename = supp_pdf,
      width = 15.0,
      height = 4.45,
      onefile = TRUE
    )
    for (nm in names(all_supp_plots)) {
      print(all_supp_plots[[nm]])
    }
    grDevices::dev.off()
    TRUE
  }, error = function(e) {
    try(grDevices::dev.off(), silent = TRUE)
    message("Combined supplementary PDF was not created: ", e$message)
    FALSE
  })
  
  if (!pdf_ok) {
    message("Individual supplementary PNG/PDF figures were still saved normally.")
  }
}

## ============================================================
## Save Excel workbook
## ============================================================
xlsx_file <- file.path(out_dir, "Supplementary_MTAG_Figure_Summary.xlsx")

if (file.exists(xlsx_file)) {
  try(unlink(xlsx_file, force = TRUE), silent = TRUE)
}

wb <- openxlsx::createWorkbook()

openxlsx::addWorksheet(wb, "Summary")
openxlsx::writeData(wb, "Summary", summary_df)
openxlsx::freezePane(wb, "Summary", firstRow = TRUE)
openxlsx::setColWidths(wb, "Summary", cols = 1:ncol(summary_df), widths = "auto")

openxlsx::addWorksheet(wb, "Lead_SNPs")
if (nrow(lead_df) > 0) {
  openxlsx::writeData(wb, "Lead_SNPs", lead_df)
} else {
  openxlsx::writeData(
    wb, "Lead_SNPs",
    data.frame(Note = "No lead SNPs passed threshold in supplementary traits.")
  )
}
openxlsx::freezePane(wb, "Lead_SNPs", firstRow = TRUE)
openxlsx::setColWidths(wb, "Lead_SNPs", cols = 1:max(1, ncol(lead_df)), widths = "auto")

readme_text <- data.frame(
  Item = c(
    "Base directory",
    "Output directory",
    "Main traits excluded",
    "Supplementary discovery rule",
    "Abbreviation source",
    "Overlap handling",
    "Lead SNP rule",
    "GWAS threshold",
    "Suggestive threshold",
    "Notes"
  ),
  Details = c(
    base_dir,
    out_dir,
    paste(main_trait_ids, collapse = ", "),
    "All files matching DGWAS-*_trait_2.txt under base_dir, excluding main_trait_ids",
    "trait_abbr_map and trait_name_map in this script",
    "Dynamic y-axis upper limit based on tallest peak + added headroom; annotations placed relative to y_top",
    paste0("Distance pruning within ", lead_window_kb, " kb at P <= ", format(lead_p_threshold, scientific = TRUE)),
    format(genomewide_p, scientific = TRUE),
    format(suggestive_p, scientific = TRUE),
    "Titles are exact abbreviations from the mapping; individual PNG/PDF and combined PDF are saved."
  ),
  stringsAsFactors = FALSE
)

openxlsx::addWorksheet(wb, "README")
openxlsx::writeData(wb, "README", readme_text)
openxlsx::setColWidths(wb, "README", cols = 1:2, widths = "auto")

openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)

message("Done. Supplementary figures saved in: ", out_dir)
message("Excel workbook saved as: ", xlsx_file)