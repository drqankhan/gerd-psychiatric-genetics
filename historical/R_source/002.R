# ============================================================
# GERD vs psychiatric traits
# One composite Figure 2 with aligned y-axes and separately
# controlled y-axis titles
#
# Figure 1  = observed SNP-based heritability only
# Figure 2  = genetic correlations + trait-pair matrix +
#             local significant correlations + shared-locus matrix
#
# Key fixes:
# - panel y-axes are aligned with cowplot::align_plots(axis = "l")
# - y-axis titles are removed from the plots themselves
# - titles are added separately in a fixed left column
# - trait labels are manually cleaned for publication
# - trait labels appear only once (in p_mat), not repeated in p_shared
# - p_rg, p_mat, and p_local_counts now use one shared x-position system
#   so bars/columns align perfectly
# - red and blue bars are narrower
# - spacing between trait-based bars on the x-axis is reduced
# - GERD order is fixed so it stays at the bottom in both Figure 1 and Figure 2
# ============================================================

rm(list = ls())
options(stringsAsFactors = FALSE)
Sys.setenv(LANGUAGE = "en")

pkgs <- c(
  "readxl", "dplyr", "tidyr", "stringr", "ggplot2",
  "patchwork", "cowplot", "scales", "tibble",
  "showtext", "sysfonts"
)
to_install <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(to_install) > 0) install.packages(to_install)

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(patchwork)
library(cowplot)
library(scales)
library(tibble)
library(showtext)
library(sysfonts)

# =========================
# 1) Paths
# =========================
in_dir <- "X:/application/dis-dis/ldsc-master/LDSC score figure/New style"

curation_xlsx <- file.path(in_dir, "GERD_psychiatric_trait_curation.xlsx")
global_xlsx   <- file.path(in_dir, "Fig2a_global.xlsx")
h2_xlsx       <- file.path(in_dir, "Fig2a_heritability.xlsx")
sg_zip        <- file.path(in_dir, "out dir.zip")
cyto_path     <- file.path(in_dir, "cytoBand_hg19.txt.gz")

out_dir <- file.path(in_dir, "one_composite_fig2_aligned_axes_fixed_spacing")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

out_fig1_pdf <- file.path(out_dir, "Figure1_observed_h2_only.pdf")
out_fig1_png <- file.path(out_dir, "Figure1_observed_h2_only.png")
out_fig2_pdf <- file.path(out_dir, "Figure2_composite_aligned_axes_fixed_spacing.pdf")
out_fig2_png <- file.path(out_dir, "Figure2_composite_aligned_axes_fixed_spacing.png")

target_trait <- "GERD"

manual_keep_ids <- c(
  "DGWAS-4100",
  "DGWAS-5561",
  "DGWAS-5560",
  "DGWAS-72",
  "DGWAS-369",
  "DGWAS-2591",
  "DGWAS-4096",
  "DGWAS-546",
  "DGWAS-79",
  "DGWAS-1587"
)

shared_min_traits <- 2
max_shared_loci   <- 10
sig_method        <- "bonf"
alpha_local       <- 0.05
order_shared_by   <- "sharing"

# =========================
# 2) Font
# =========================
arial_path <- "C:/Windows/Fonts/arial.ttf"
if (file.exists(arial_path)) {
  font_add("myfont", arial_path)
  base_family <- "myfont"
} else {
  base_family <- "sans"
}
showtext_auto(TRUE)

# =========================
# 3) Helpers
# =========================
clean_names_simple <- function(x) {
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  x
}

safe_num <- function(x) suppressWarnings(as.numeric(x))

theme_nature <- function(base_size = 9, base_family = "sans") {
  theme_classic(base_family = base_family, base_size = base_size) +
    theme(
      axis.title = element_text(size = base_size + 1),
      axis.text  = element_text(size = base_size),
      axis.line  = element_line(linewidth = 0.4),
      axis.ticks = element_line(linewidth = 0.35),
      plot.margin = margin(4, 4, 4, 4),
      legend.position = "top",
      legend.title = element_blank(),
      legend.key.size = unit(3.8, "mm"),
      legend.text = element_text(size = base_size)
    )
}

save_plot_dual <- function(plot_obj, pdf_file, png_file, width, height, dpi = 450) {
  if (capabilities("cairo")) {
    ggsave(
      filename = pdf_file, plot = plot_obj,
      device = grDevices::cairo_pdf,
      width = width, height = height, units = "in",
      bg = "white", limitsize = FALSE
    )
  } else {
    ggsave(
      filename = pdf_file, plot = plot_obj,
      device = "pdf",
      width = width, height = height, units = "in",
      bg = "white", limitsize = FALSE
    )
  }
  
  ggsave(
    filename = png_file, plot = plot_obj,
    width = width, height = height, units = "in",
    dpi = dpi, bg = "white", limitsize = FALSE
  )
}

read_sheet_detect_header <- function(path, sheet) {
  raw <- read_excel(path, sheet = sheet, col_names = FALSE)
  raw_chr <- raw %>% mutate(across(everything(), as.character))
  has_trait_id <- apply(raw_chr, 1, function(z) any(trimws(tolower(z)) == "trait_id"))
  if (!any(has_trait_id)) stop("Could not detect header row with 'trait_id' in sheet: ", sheet)
  header_row <- which(has_trait_id)[1]
  dat <- read_excel(path, sheet = sheet, skip = header_row - 1)
  names(dat) <- clean_names_simple(names(dat))
  dat
}

safe_read_sg_zip <- function(member, zipfile) {
  tryCatch({
    tmpdir <- tempfile("sgzip_")
    dir.create(tmpdir, recursive = TRUE, showWarnings = FALSE)
    unzip(zipfile, files = member, exdir = tmpdir)
    extracted <- file.path(tmpdir, member)
    read.table(
      extracted, header = TRUE, stringsAsFactors = FALSE,
      sep = "", fill = TRUE, check.names = FALSE
    )
  }, error = function(e) NULL)
}

cytoband_label <- function(chr, start, end, cyto_df = NULL) {
  chr   <- as.character(chr)
  start <- as.numeric(start)
  end   <- as.numeric(end)
  
  if (is.null(cyto_df)) {
    return(paste0("chr", chr, ":", round(start / 1e6, 1), "-", round(end / 1e6, 1), "Mb"))
  }
  
  cb <- cyto_df[cyto_df$chr == chr & cyto_df$start < end & cyto_df$end > start, ]
  if (nrow(cb) == 0) {
    return(paste0("chr", chr, ":", round(start / 1e6, 1), "-", round(end / 1e6, 1), "Mb"))
  }
  
  cb <- cb[order(cb$start), ]
  b1 <- cb$band[1]
  b2 <- cb$band[nrow(cb)]
  if (b1 == b2) paste0(chr, b1) else paste0(chr, b1, "\u2013", b2)
}

# =========================
# 4) Read inputs
# =========================
stopifnot(file.exists(global_xlsx))
stopifnot(file.exists(h2_xlsx))
stopifnot(file.exists(sg_zip))

cur <- NULL
if (file.exists(curation_xlsx)) {
  cur <- read_sheet_detect_header(curation_xlsx, "Recommended_main") %>%
    mutate(across(where(is.character), ~str_squish(.x))) %>%
    mutate(
      trait_id    = as.character(trait_id),
      short_label = if ("short_label" %in% names(.)) as.character(short_label) else NA_character_,
      raw_name    = if ("raw_name" %in% names(.)) as.character(raw_name) else short_label
    ) %>%
    distinct(trait_id, .keep_all = TRUE)
}

rg_raw <- read_excel(global_xlsx) %>% rename_with(clean_names_simple)
h2_raw <- read_excel(h2_xlsx) %>% rename_with(clean_names_simple)

if (!"trait_a_name" %in% names(rg_raw)) rg_raw$trait_a_name <- rg_raw$trait_a_id
if (!"trait_b_name" %in% names(rg_raw)) rg_raw$trait_b_name <- rg_raw$trait_b_id
if (!"trait_name"   %in% names(h2_raw)) h2_raw$trait_name   <- h2_raw$trait_id

rg_raw <- rg_raw %>%
  mutate(
    trait_a_id   = as.character(trait_a_id),
    trait_b_id   = as.character(trait_b_id),
    trait_a_name = as.character(trait_a_name),
    trait_b_name = as.character(trait_b_name),
    rg           = safe_num(rg),
    se           = safe_num(se),
    p_adj        = safe_num(p_adj)
  )

h2_raw <- h2_raw %>%
  mutate(
    trait_id       = as.character(trait_id),
    trait_name     = as.character(trait_name),
    h2_observed    = safe_num(h2_observed),
    h2_observed_se = safe_num(h2_observed_se)
  )

all_gerd_pairs <- rg_raw %>%
  filter(trait_a_id == target_trait | trait_b_id == target_trait) %>%
  mutate(
    flip = trait_a_id == target_trait,
    trait_id = ifelse(flip, trait_b_id, trait_a_id),
    raw_name_source = ifelse(flip, trait_b_name, trait_a_name)
  ) %>%
  filter(!is.na(trait_id), trait_id != "", trait_id != target_trait) %>%
  group_by(trait_id) %>%
  slice_min(order_by = p_adj, n = 1, with_ties = FALSE) %>%
  ungroup()

selected_main <- tibble(trait_id = manual_keep_ids) %>%
  left_join(
    all_gerd_pairs %>% transmute(trait_id, raw_name_source, rg, se, p_adj),
    by = "trait_id"
  ) %>%
  left_join(
    if (!is.null(cur)) cur %>% select(any_of(c("trait_id", "short_label", "raw_name"))) else tibble(trait_id = character()),
    by = "trait_id"
  ) %>%
  left_join(
    h2_raw %>% select(trait_id, h2_observed, h2_observed_se),
    by = "trait_id"
  )

missing_keep <- selected_main$trait_id[is.na(selected_main$rg)]
if (length(missing_keep) > 0) {
  stop("These manual_keep_ids were not found among GERD-paired traits in Fig2a_global.xlsx: ",
       paste(missing_keep, collapse = ", "))
}

selected_main <- selected_main %>%
  mutate(
    raw_name = ifelse(is.na(raw_name) | raw_name == "", raw_name_source, raw_name),
    short_label = case_when(
      trait_id == "DGWAS-4100" ~ "Smoking dependence",
      trait_id == "DGWAS-5561" ~ "MDD (ICD-10)",
      trait_id == "DGWAS-5560" ~ "Depression (broad)",
      trait_id == "DGWAS-72"   ~ "Depression/dysthymia",
      trait_id == "DGWAS-369"  ~ "Anxiety disorders",
      trait_id == "DGWAS-2591" ~ "Mood disorders",
      trait_id == "DGWAS-4096" ~ "Sleep disorders",
      trait_id == "DGWAS-546"  ~ "Substance use",
      trait_id == "DGWAS-79"   ~ "Any mental disorder",
      trait_id == "DGWAS-1587" ~ "Somatoform disorder",
      TRUE ~ ifelse(is.na(short_label) | short_label == "", raw_name, short_label)
    ),
    display_label = short_label
  )

# =========================
# 5) SUPERGNOVA
# =========================
zip_manifest <- unzip(sg_zip, list = TRUE)
sg_members <- zip_manifest$Name[
  grepl(paste0("(^|/)", target_trait, "_vs_.*_chr[0-9]+\\.txt$"), zip_manifest$Name)
]

sg_meta <- tibble(member = sg_members) %>%
  mutate(
    trait_id = str_match(basename(member), paste0("^", target_trait, "_vs_(.+)_chr[0-9]+\\.txt$"))[, 2]
  ) %>%
  filter(!is.na(trait_id), trait_id != "")

sg_list <- lapply(seq_len(nrow(sg_meta)), function(i) {
  d <- safe_read_sg_zip(sg_meta$member[i], sg_zip)
  if (is.null(d)) return(NULL)
  if (!all(c("chr", "start", "end", "p") %in% names(d))) return(NULL)
  
  d %>%
    mutate(
      trait_id = sg_meta$trait_id[i],
      chr   = gsub("^chr", "", as.character(chr)),
      start = safe_num(start),
      end   = safe_num(end),
      p     = safe_num(p),
      rho   = if ("rho"  %in% names(.)) safe_num(rho)  else NA_real_,
      corr  = if ("corr" %in% names(.)) safe_num(corr) else NA_real_
    ) %>%
    select(trait_id, chr, start, end, p, rho, corr)
})

sg_all <- bind_rows(sg_list) %>%
  filter(!is.na(chr), !is.na(start), !is.na(end), !is.na(p)) %>%
  distinct(trait_id, chr, start, end, .keep_all = TRUE)

if (!file.exists(cyto_path)) {
  try(
    download.file(
      "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/cytoBand.txt.gz",
      cyto_path, mode = "wb"
    ),
    silent = TRUE
  )
}

cyto <- NULL
if (file.exists(cyto_path)) {
  cyto <- tryCatch({
    x <- read.table(gzfile(cyto_path), sep = "\t", header = FALSE, stringsAsFactors = FALSE)
    colnames(x) <- c("chrom", "start", "end", "band", "stain")
    x$chr <- gsub("^chr", "", x$chrom)
    x
  }, error = function(e) NULL)
}

sg_sig <- if (nrow(sg_all) > 0) {
  sg_all %>%
    group_by(trait_id) %>%
    mutate(
      n_blocks = n(),
      q = p.adjust(p, method = "BH"),
      sig = if (sig_method == "fdr") q < alpha_local else p < alpha_local / pmax(1, n_blocks)
    ) %>%
    ungroup() %>%
    mutate(
      locus_key = paste0(chr, ":", start, ":", end),
      locus_label = mapply(cytoband_label, chr, start, end, MoreArgs = list(cyto_df = cyto)),
      abs_effect = dplyr::coalesce(abs(corr), abs(rho), 0)
    )
} else {
  tibble(
    trait_id = character(), chr = character(), start = numeric(), end = numeric(),
    p = numeric(), rho = numeric(), corr = numeric(), n_blocks = integer(),
    q = numeric(), sig = logical(), locus_key = character(),
    locus_label = character(), abs_effect = numeric()
  )
}

sig_edges_all <- sg_sig %>% filter(sig)

sig_counts_by_trait <- sig_edges_all %>%
  count(trait_id, name = "n_sig_local")

selected_main <- selected_main %>%
  left_join(sig_counts_by_trait, by = "trait_id") %>%
  mutate(n_sig_local = replace_na(n_sig_local, 0L))

# =========================
# 6) Plotting data
# =========================
rg2 <- selected_main %>%
  transmute(
    trait_id,
    display_label,
    rg
  )

trait_order <- rg2$trait_id
n_traits <- length(trait_order)

# one common top-to-bottom order across panels
panel_order <- c(trait_order, target_trait)

# for ggplot discrete y-axis, reversed factor levels keep GERD at the bottom
panel_levels_y <- rev(panel_order)

# One common x system for trait-based panels
x_centers <- seq(1, by = 0.60, length.out = n_traits)

# Bar widths
bar_width_rg    <- 0.24
bar_width_local <- 0.24

# Common x limits
x_min <- min(x_centers) - 0.32
x_max <- max(x_centers) + 0.30

x_map <- tibble(
  trait_id = trait_order,
  x = x_centers
)

trait_x_map <- x_map %>%
  left_join(
    rg2 %>% transmute(trait_id, short_label = display_label),
    by = "trait_id"
  ) %>%
  rename(trait_x = x)

trait_y_map <- tibble(
  trait_id = rev(trait_order),
  trait_y  = seq_along(rev(trait_order))
) %>%
  left_join(
    rg2 %>% transmute(trait_id, short_label = display_label),
    by = "trait_id"
  )

h2_plot <- h2_raw %>%
  filter(trait_id %in% c(trait_order, target_trait)) %>%
  transmute(
    trait_id,
    trait_name,
    h2_plot = h2_observed
  ) %>%
  left_join(
    bind_rows(
      selected_main %>% transmute(trait_id, short_label = display_label),
      tibble(trait_id = target_trait, short_label = target_trait)
    ),
    by = "trait_id"
  ) %>%
  mutate(
    short_label = ifelse(is.na(short_label) | short_label == "", trait_name, short_label)
  )

h2_plot <- tibble(trait_id = panel_order) %>%
  left_join(h2_plot, by = "trait_id") %>%
  mutate(
    group = ifelse(trait_id == target_trait, target_trait, "Other traits"),
    trait_id = factor(trait_id, levels = panel_levels_y)
  )

local_counts <- tibble(trait_id = trait_order) %>%
  left_join(
    selected_main %>% transmute(trait_id, short_label = display_label, n_sig = n_sig_local),
    by = "trait_id"
  ) %>%
  left_join(trait_x_map, by = c("trait_id", "short_label")) %>%
  mutate(
    n_sig = replace_na(n_sig, 0L)
  )

sig_subset <- sig_edges_all %>% filter(trait_id %in% trait_order)

display_shared <- NULL
shared_matrix_df <- NULL

if (nrow(sig_subset) > 0) {
  shared_loci_selected <- sig_subset %>%
    group_by(locus_key, locus_label, chr, start, end) %>%
    summarise(
      n_traits = n_distinct(trait_id),
      best_p = min(p, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(chr_num = suppressWarnings(as.numeric(chr))) %>%
    filter(n_traits >= shared_min_traits)
  
  if (nrow(shared_loci_selected) > 0) {
    if (order_shared_by == "genomic") {
      shared_loci_selected <- shared_loci_selected %>%
        arrange(chr_num, start, end, desc(n_traits), best_p)
    } else {
      shared_loci_selected <- shared_loci_selected %>%
        arrange(desc(n_traits), best_p, chr_num, start, end)
    }
    
    display_shared <- shared_loci_selected %>%
      slice_head(n = max_shared_loci)
    
    dup_lab <- duplicated(display_shared$locus_label) | duplicated(display_shared$locus_label, fromLast = TRUE)
    display_shared <- display_shared %>%
      mutate(
        locus_axis_label = ifelse(dup_lab, paste0(locus_label, "\nchr", chr), locus_label),
        x_pos = seq_len(n())
      )
    
    shared_hits <- sig_subset %>%
      semi_join(display_shared, by = "locus_key") %>%
      distinct(trait_id, locus_key) %>%
      mutate(hit = TRUE)
    
    shared_matrix_df <- tidyr::expand_grid(
      locus_key = display_shared$locus_key,
      trait_id  = rev(trait_order)
    ) %>%
      left_join(display_shared %>% select(locus_key, locus_axis_label, x_pos, n_traits), by = "locus_key") %>%
      left_join(trait_y_map, by = "trait_id") %>%
      left_join(shared_hits, by = c("trait_id", "locus_key")) %>%
      mutate(hit = replace_na(hit, FALSE))
  }
}

bg <- expand_grid(
  trait_id_panel = trait_order,
  pair_id = trait_order
) %>%
  left_join(x_map, by = c("pair_id" = "trait_id")) %>%
  mutate(
    trait_id = factor(trait_id_panel, levels = panel_levels_y),
    y = trait_id
  )

hits <- bind_rows(
  tibble(pair_id = trait_order, trait_id_panel = trait_order),
  tibble(pair_id = trait_order, trait_id_panel = target_trait)
) %>%
  left_join(x_map, by = c("pair_id" = "trait_id")) %>%
  mutate(
    trait_id = factor(trait_id_panel, levels = panel_levels_y),
    y = trait_id
  )

lines <- tibble(
  pair_id = trait_order,
  y1 = factor(trait_order, levels = panel_levels_y),
  y2 = factor(rep(target_trait, length(trait_order)), levels = panel_levels_y)
) %>%
  left_join(x_map, by = c("pair_id" = "trait_id"))

y_lab_map <- c(
  setNames(rg2$display_label, rg2$trait_id),
  setNames(target_trait, target_trait)
)

# =========================
# 7) Colors
# =========================
COL_BLUE   <- "#2C7FB8"
COL_RED    <- "#E64B35"
COL_GERD   <- "#F4A742"
COL_FAINT  <- "#D9D9D9"
COL_DARK   <- "#3A3A3A"
COL_GRID   <- "#ECECEC"

fill_map <- c("Other traits" = COL_BLUE, "GERD" = COL_GERD)

# =========================
# 8) Figure 1
# =========================
xmax_h2 <- suppressWarnings(max(h2_plot$h2_plot, na.rm = TRUE))
if (!is.finite(xmax_h2)) xmax_h2 <- 0.01
xmax_h2 <- max(xmax_h2, 0.01)

h2_label_x <- h2_plot$h2_plot + 0.03 * xmax_h2

fig1 <- ggplot(h2_plot, aes(x = h2_plot, y = trait_id, fill = group)) +
  geom_col(width = 0.50, na.rm = TRUE) +
  geom_text(
    aes(x = h2_label_x, label = sprintf("%.2f", h2_plot)),
    hjust = 1,
    size = 5,
    family = base_family,
    na.rm = TRUE
  ) +
  scale_fill_manual(values = fill_map, breaks = c("Other traits", "GERD")) +
  scale_x_reverse(
    limits = c(xmax_h2 * 1.08, 0),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(x = "Observed SNP-based heritability", y = NULL) +
  theme_nature(11, base_family) +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y  = element_blank(),
    legend.justification = "left",
    legend.box.just = "left"
  )

# =========================
# 9) Figure 2 panels
# =========================
rg_lim_low  <- min(rg2$rg, 0, na.rm = TRUE)
rg_lim_high <- max(rg2$rg, 0, na.rm = TRUE)
pad <- 0.08 * (rg_lim_high - rg_lim_low + 1e-9)

p_rg <- ggplot(
  rg2 %>% left_join(x_map, by = "trait_id"),
  aes(x = x, y = rg)
) +
  geom_col(fill = COL_RED, width = bar_width_rg) +
  geom_text(
    aes(label = sprintf("%.2f", rg)),
    vjust = -0.28,
    size = 5,
    family = base_family
  ) +
  geom_hline(yintercept = 0, linewidth = 0.35) +
  scale_x_continuous(
    limits = c(x_min, x_max),
    breaks = x_centers,
    labels = rep("", n_traits),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    limits = c(rg_lim_low - pad, rg_lim_high + pad),
    breaks = pretty_breaks(n = 5)
  ) +
  labs(y = NULL, x = NULL) +
  theme_nature(12, base_family) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(4, 4, 4, 4)
  )

p_mat <- ggplot() +
  geom_point(data = bg, aes(x = x, y = trait_id), color = COL_FAINT, size = 2) +
  geom_segment(
    data = lines,
    aes(x = x, xend = x, y = y1, yend = y2),
    linewidth = 0.42,
    lineend = "round",
    color = COL_DARK
  ) +
  geom_point(data = hits, aes(x = x, y = trait_id), color = COL_BLUE, size = 5) +
  scale_x_continuous(
    limits = c(x_min, x_max),
    breaks = x_centers,
    labels = rep("", n_traits),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(
    limits = panel_levels_y,
    labels = y_lab_map,
    drop = FALSE
  ) +
  labs(x = NULL, y = NULL) +
  theme_nature(12, base_family) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line = element_blank(),
    axis.text.y = element_text(size = 12),
    plot.margin = margin(4, 4, 4, 4)
  )

max_total_local <- max(local_counts$n_sig, na.rm = TRUE)
if (!is.finite(max_total_local)) max_total_local <- 1

p_local_counts <- ggplot(local_counts, aes(x = trait_x, y = -n_sig)) +
  geom_col(fill = COL_BLUE, width = bar_width_local) +
  geom_hline(yintercept = 0, linewidth = 0.35) +
  geom_text(aes(y = -0.12, label = n_sig), size = 5, vjust = 1, family = base_family) +
  scale_x_continuous(
    limits = c(x_min, x_max),
    breaks = x_centers,
    labels = rep("", n_traits),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    labels = function(x) abs(x),
    breaks = -pretty(c(0, max_total_local), n = 4),
    limits = c(-(max_total_local + 0.6), 0.55)
  ) +
  labs(y = NULL, x = NULL) +
  theme_nature(12, base_family) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(4, 4, 1, 4)
  )

if (is.null(display_shared) || nrow(display_shared) == 0 || is.null(shared_matrix_df) || nrow(shared_matrix_df) == 0) {
  p_shared <- ggplot() +
    annotate(
      "text", x = 1, y = 1,
      label = "No shared significant loci met the display criteria",
      hjust = 0, family = base_family, size = 3.0, color = "grey35"
    ) +
    xlim(0.5, 2) + ylim(0.5, 2) +
    theme_void(base_family = base_family)
} else {
  n_trait_rows <- nrow(trait_y_map)
  
  p_shared <- ggplot() +
    geom_tile(
      data = shared_matrix_df,
      aes(x = x_pos, y = trait_y),
      width = 0.40, height = 0.82,
      fill = "white", color = COL_GRID, linewidth = 0.35
    ) +
    geom_tile(
      data = shared_matrix_df %>% filter(hit),
      aes(x = x_pos, y = trait_y),
      width = 0.34, height = 0.62,
      fill = COL_BLUE, color = COL_BLUE, linewidth = 0.8
    ) +
    geom_point(
      data = display_shared,
      aes(x = x_pos, y = n_trait_rows + 0.75),
      shape = 21, size = 7, stroke = 0.45,
      fill = "white", color = "grey40"
    ) +
    geom_text(
      data = display_shared,
      aes(x = x_pos, y = n_trait_rows + 0.75, label = n_traits),
      size = 5, family = base_family, color = "grey20"
    ) +
    scale_x_continuous(
      breaks = display_shared$x_pos,
      labels = display_shared$locus_axis_label,
      limits = c(0.5, max(display_shared$x_pos) + 0.5),
      expand = expansion(mult = c(0.01, 0.01))
    ) +
    scale_y_continuous(
      breaks = trait_y_map$trait_y,
      labels = trait_y_map$short_label,
      limits = c(0.5, n_trait_rows + 1.2),
      expand = expansion(mult = c(0, 0))
    ) +
    annotate(
      "text", x = 0.55, y = n_trait_rows + 0.75,
      label = "n", hjust = 0, vjust = 0.5,
      size = 5, family = base_family, color = "grey30"
    ) +
    labs(x = NULL, y = NULL) +
    theme_nature(12, base_family) +
    theme(
      axis.title = element_blank(),
      axis.line.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.x = element_text(angle = 38, hjust = 1, vjust = 1, size = 12),
      axis.text.y = element_text(size = 12),
      plot.margin = margin(0, 4, 4, 4)
    )
}

# Align the four panel plotting regions on the left axis line
aligned_panels <- cowplot::align_plots(
  p_rg, p_mat, p_local_counts, p_shared,
  align = "v", axis = "l"
)

# Separate y-axis title column
title_col_width <- 0.09
panel_col_width <- 0.91

blank_title <- cowplot::ggdraw()

title_rg <- cowplot::ggdraw() +
  cowplot::draw_label(
    "Genetic correlations",
    x = 0.5, y = 0.5,
    angle = 90,
    size = 15,
    fontfamily = base_family
  )

title_local <- cowplot::ggdraw() +
  cowplot::draw_label(
    "No. regions with significant\nlocal genetic correlations",
    x = 0.5, y = 0.5,
    angle = 90,
    size = 15,
    fontfamily = base_family
  )

row1 <- cowplot::plot_grid(title_rg,   aligned_panels[[1]], ncol = 2, rel_widths = c(title_col_width, panel_col_width))
row2 <- cowplot::plot_grid(blank_title, aligned_panels[[2]], ncol = 2, rel_widths = c(title_col_width, panel_col_width))
row3 <- cowplot::plot_grid(title_local, aligned_panels[[3]], ncol = 2, rel_widths = c(title_col_width, panel_col_width))
row4 <- cowplot::plot_grid(blank_title, aligned_panels[[4]], ncol = 2, rel_widths = c(title_col_width, panel_col_width))

fig2 <- cowplot::plot_grid(
  row1, row2, row3, row4,
  ncol = 1,
  rel_heights = c(1.08, 1.35, 1.00, 1.10),
  align = "none"
)

# =========================
# 10) Save
# =========================
save_plot_dual(fig1, out_fig1_pdf, out_fig1_png, width = 9.2, height = 10.8)
save_plot_dual(fig2, out_fig2_pdf, out_fig2_png, width = 12.0, height = 12.0)

print(fig1)
print(fig2)

showtext_auto(FALSE)