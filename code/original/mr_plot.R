# ============================================================
# Bidirectional MR forest plot in example style
# - Uses the USER-PROVIDED DGWAS trait maps exactly
# - Reads from extracted folders on your machine
# - One colour per psychiatric disorder (same in both directions)
# - Adds table columns for SNP, OR (95% CI), and P value
# ============================================================

# -----------------------------
# 0) Packages
# -----------------------------
req_pkgs <- c("ggplot2", "dplyr", "stringr", "patchwork")
new_pkgs <- req_pkgs[!req_pkgs %in% rownames(installed.packages())]
if (length(new_pkgs) > 0) {
  install.packages(new_pkgs, repos = "https://cloud.r-project.org")
}
invisible(lapply(req_pkgs, library, character.only = TRUE))

# -----------------------------
# 1) User settings
# -----------------------------
forward_source <- "X:/application/dis-dis/26-2-10-hg19_mr/Data for forward MR"
reverse_source <- "X:/application/dis-dis/26-1-24-Reverse_MR/data for reverse MR"
outdir         <- "X:/application/dis-dis/Bidirectional_MR_Figure"

# Recommended for the journal-style table + forest figure:
effect_scale <- "or"         # "or" or "beta"
star_mode    <- "nominal"    # "nominal" or "fdr"
use_short_labels <- TRUE
show_disorder_legend <- FALSE
p_digits <- 2

# -----------------------------
# 2) Exact user trait maps
# -----------------------------
trait_abbr_map <- c(
  "DGWAS-5694" = "GERD",
  "DGWAS-5964" = "GERD",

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
  "DGWAS-5964" = "GERD",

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

preferred_id_order <- setdiff(names(trait_abbr_map), c("DGWAS-5694", "DGWAS-5964"))

# disorder-specific colours (same colour for forward and reverse rows of the same psychiatric trait)
base_cols <- c(
  "#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00",
  "#56B4E9", "#882255", "#44AA99", "#AA4499", "#117733",
  "#332288", "#88CCEE", "#999933", "#DDCC77", "#661100",
  "#6699CC", "#AA4466", "#4477AA", "#228833", "#CCBB44"
)
trait_colour_map <- stats::setNames(rep(base_cols, length.out = length(preferred_id_order)), preferred_id_order)

# -----------------------------
# 3) Helper functions
# -----------------------------
normalize_slashes <- function(x) gsub("\\\\", "/", x)

stop_if_missing_dir <- function(path_string) {
  if (!dir.exists(path_string)) stop("Folder not found: ", path_string)
}

list_members <- function(root) {
  normalize_slashes(list.files(root, recursive = TRUE, full.names = FALSE, all.files = TRUE, no.. = TRUE))
}

read_member_csv <- function(root, member) {
  if (length(member) == 0 || is.na(member[1]) || !nzchar(member[1])) {
    stop("Invalid member path supplied to read_member_csv().")
  }
  full_path <- normalize_slashes(file.path(root, member[1]))
  if (!file.exists(full_path)) {
    stop("File not found: ", full_path)
  }
  utils::read.csv(full_path, check.names = FALSE, stringsAsFactors = FALSE)
}

standardize_dgwas_id <- function(x) {
  x <- as.character(x)
  x <- stringr::str_trim(x)
  x <- toupper(x)
  x <- stringr::str_replace_all(x, "_", "-")
  x <- stringr::str_replace(x, "^DGWAS", "DGWAS-")
  x <- ifelse(grepl("^DGWAS-[0-9]+$", x), x, paste0("DGWAS-", stringr::str_extract(x, "[0-9]+")))
  x[is.na(stringr::str_extract(x, "[0-9]+"))] <- NA_character_
  x
}

clean_trait_label <- function(x) {
  x |>
    stringr::str_replace_all("_", " ") |>
    stringr::str_replace_all("\\s+", " ") |>
    stringr::str_trim()
}

first_existing_col <- function(df, candidates) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

safe_count_unique_snps <- function(root, dat_member) {
  if (length(dat_member) == 0 || is.na(dat_member[1]) || !nzchar(dat_member[1])) return(NA_real_)
  full_path <- normalize_slashes(file.path(root, dat_member[1]))
  if (!file.exists(full_path)) return(NA_real_)

  x <- tryCatch(read_member_csv(root, dat_member[1]), error = function(e) NULL)
  if (is.null(x) || nrow(x) == 0) return(NA_real_)

  snp_col <- first_existing_col(x, c("SNP", "snp", "rsid", "RSID", "variant_id"))
  if (is.na(snp_col)) return(NA_real_)

  if ("mr_keep" %in% colnames(x)) {
    keep_idx <- isTRUE(x$mr_keep) | (!is.na(x$mr_keep) & x$mr_keep %in% c(TRUE, "TRUE", "True", 1, "1"))
    if (any(keep_idx, na.rm = TRUE)) x <- x[keep_idx, , drop = FALSE]
  }

  length(unique(stats::na.omit(x[[snp_col]])))
}

label_from_map <- function(id_vec, long = FALSE) {
  id_vec <- as.character(id_vec)
  if (long) {
    out <- unname(trait_name_map[id_vec])
  } else {
    out <- unname(trait_abbr_map[id_vec])
  }
  out
}

compute_effect_columns <- function(df, effect_scale = c("or", "beta")) {
  effect_scale <- match.arg(effect_scale)

  if (effect_scale == "or") {
    if (!"or" %in% names(df) || all(is.na(df$or))) {
      df$or <- exp(df$b)
    }
    df$effect <- as.numeric(df$or)
    df$ci_low <- exp(as.numeric(df$lo_ci))
    df$ci_high <- exp(as.numeric(df$up_ci))
    df$ref_line <- 1
    df$table_estimate <- sprintf(
      paste0("%.", p_digits, "f (%.", p_digits, "f, %.", p_digits, "f)"),
      df$effect, df$ci_low, df$ci_high
    )
    df$table_header <- "OR (95% CI)"
  } else {
    df$effect <- as.numeric(df$b)
    df$ci_low <- as.numeric(df$lo_ci)
    df$ci_high <- as.numeric(df$up_ci)
    df$ref_line <- 0
    df$table_estimate <- sprintf(
      paste0("%.", p_digits, "f (%.", p_digits, "f, %.", p_digits, "f)"),
      df$effect, df$ci_low, df$ci_high
    )
    df$table_header <- "beta (95% CI)"
  }
  df
}

format_pval <- function(p) {
  p <- as.numeric(p)
  out <- ifelse(
    is.na(p),
    NA_character_,
    ifelse(p < 0.001, format(p, scientific = TRUE, digits = 2), sprintf("%.3f", p))
  )
  out
}

# -----------------------------
# 4) Validate folders and detect files
# -----------------------------
stop_if_missing_dir(forward_source)
stop_if_missing_dir(reverse_source)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

forward_members_all <- list_members(forward_source)
reverse_members_all <- list_members(reverse_source)

forward_summary_members <- grep(
  "^result/2\\.hg37/5e8ivw/.*\\.csv$",
  forward_members_all,
  value = TRUE,
  perl = TRUE
)
if (length(forward_summary_members) == 0) {
  forward_summary_members <- grep(
    "^result/1\\.Original data/5e8ivw/.*\\.csv$",
    forward_members_all,
    value = TRUE,
    perl = TRUE
  )
}

forward_mrresult_members <- grep(
  "^result/(2\\.hg37|1\\.Original data)/5e8/DGWAS-[^/]+/DGWAS-(5694|5964)/mr_result\\.csv$",
  forward_members_all,
  value = TRUE,
  perl = TRUE
)

reverse_summary_member <- grep(
  "^result/1e5ivw/DGWAS-(5964|5694)\\.csv$",
  reverse_members_all,
  value = TRUE,
  perl = TRUE
)

reverse_mrresult_members <- grep(
  "^result/1e5/DGWAS-(5964|5694)/.+/mr_result\\.csv$",
  reverse_members_all,
  value = TRUE,
  perl = TRUE
)

if (length(forward_summary_members) == 0 && length(forward_mrresult_members) == 0) {
  stop(
    "No forward MR csv files were found inside:\n", forward_source, "\n",
    "Expected either summary files under result/2.hg37/5e8ivw/ or result/1.Original data/5e8ivw/,\n",
    "or trait-level mr_result.csv files under result/.../5e8/..."
  )
}

if (length(reverse_summary_member) == 0 && length(reverse_mrresult_members) == 0) {
  stop(
    "No reverse MR csv files were found inside:\n", reverse_source, "\n",
    "Expected either result/1e5ivw/DGWAS-5964.csv or trait-level mr_result.csv files."
  )
}

# -----------------------------
# 5) Read forward MR
# -----------------------------
if (length(forward_summary_members) > 0) {
  forward_raw <- dplyr::bind_rows(lapply(forward_summary_members, function(m) {
    x <- read_member_csv(forward_source, m)
    x$file_member <- m
    x$mr_result_member <- m

    this_gerd_id <- if (grepl("DGWAS-5964", m, fixed = TRUE)) "DGWAS-5964" else "DGWAS-5694"
    x$dat_member <- sub("5e8ivw/(.*)\\.csv$", paste0("5e8/\\1/", this_gerd_id, "/dat.csv"), m)
    x
  }))
} else {
  forward_raw <- dplyr::bind_rows(lapply(forward_mrresult_members, function(m) {
    x <- read_member_csv(forward_source, m)
    x$file_member <- m
    x$mr_result_member <- m
    x$dat_member <- sub("mr_result\\.csv$", "dat.csv", m)
    x
  }))
}

if ("id.exposure" %in% names(forward_raw)) {
  forward_raw$gerd_id <- standardize_dgwas_id(forward_raw$id.exposure)
} else {
  forward_raw$gerd_id <- "DGWAS-5964"
}

forward_ivw <- forward_raw |>
  dplyr::filter(method == "Inverse variance weighted") |>
  dplyr::mutate(
    source      = "forward_MR",
    trait_id    = standardize_dgwas_id(id.outcome),
    gerd_id     = gerd_id,
    exposure    = "GERD",
    nsnp        = suppressWarnings(as.numeric(nsnp)),
    trait_name0 = dplyr::if_else(is.na(outcome) | outcome == "trait", NA_character_, as.character(outcome))
  ) |>
  dplyr::filter(!is.na(trait_id), trait_id != "DGWAS-5694", trait_id != "DGWAS-5964") |>
  dplyr::group_by(trait_id) |>
  dplyr::slice(1) |>
  dplyr::ungroup() |>
  dplyr::rowwise() |>
  dplyr::mutate(
    n_unique_snps = safe_count_unique_snps(forward_source, dat_member),
    nsnp_final    = dplyr::coalesce(nsnp, n_unique_snps)
  ) |>
  dplyr::ungroup()

# -----------------------------
# 6) Read reverse MR
# -----------------------------
if (length(reverse_summary_member) > 0) {
  reverse_raw <- read_member_csv(reverse_source, reverse_summary_member[1])
  reverse_raw$file_member <- reverse_summary_member[1]
  reverse_raw$mr_result_member <- reverse_summary_member[1]
  reverse_raw$dat_member <- paste0(
    "result/1e5/",
    if (grepl("DGWAS-5694", reverse_summary_member[1], fixed = TRUE)) "DGWAS-5694" else "DGWAS-5964",
    "/",
    gsub("-", "", standardize_dgwas_id(reverse_raw$id.exposure)),
    "/dat.csv"
  )
} else {
  reverse_raw <- dplyr::bind_rows(lapply(reverse_mrresult_members, function(m) {
    x <- read_member_csv(reverse_source, m)
    x$file_member <- m
    x$mr_result_member <- m
    x$dat_member <- sub("mr_result\\.csv$", "dat.csv", m)
    x
  }))
}

reverse_ivw <- reverse_raw |>
  dplyr::filter(method == "Inverse variance weighted") |>
  dplyr::mutate(
    source      = "reverse_MR",
    trait_id    = standardize_dgwas_id(id.exposure),
    exposure0   = as.character(exposure),
    outcome     = "GERD",
    nsnp        = suppressWarnings(as.numeric(nsnp))
  ) |>
  dplyr::filter(!is.na(trait_id), trait_id != "DGWAS-5694", trait_id != "DGWAS-5964") |>
  dplyr::group_by(trait_id) |>
  dplyr::slice(1) |>
  dplyr::ungroup() |>
  dplyr::rowwise() |>
  dplyr::mutate(
    n_unique_snps = safe_count_unique_snps(reverse_source, dat_member),
    nsnp_final    = dplyr::coalesce(nsnp, n_unique_snps)
  ) |>
  dplyr::ungroup()

# -----------------------------
# 7) Match only real bidirectional traits
# -----------------------------
common_ids <- intersect(unique(forward_ivw$trait_id), unique(reverse_ivw$trait_id))
common_ids <- common_ids[!is.na(common_ids)]

if (length(common_ids) == 0) {
  stop("No matched psychiatric trait IDs were found between forward and reverse IVW MR results.")
}

id_order <- c(preferred_id_order[preferred_id_order %in% common_ids], setdiff(common_ids, preferred_id_order))

trait_lookup <- data.frame(
  trait_id    = id_order,
  trait_short = label_from_map(id_order, long = FALSE),
  trait_long  = label_from_map(id_order, long = TRUE),
  stringsAsFactors = FALSE
)

forward_name_fallback <- forward_ivw |>
  dplyr::transmute(trait_id, fallback_name = clean_trait_label(trait_name0)) |>
  dplyr::filter(!is.na(fallback_name), nzchar(fallback_name)) |>
  dplyr::distinct(trait_id, .keep_all = TRUE)

reverse_name_fallback <- reverse_ivw |>
  dplyr::transmute(trait_id, fallback_name = clean_trait_label(exposure0)) |>
  dplyr::filter(!is.na(fallback_name), nzchar(fallback_name)) |>
  dplyr::distinct(trait_id, .keep_all = TRUE)

trait_lookup <- trait_lookup |>
  dplyr::left_join(forward_name_fallback, by = "trait_id") |>
  dplyr::rename(fallback_name_fwd = fallback_name) |>
  dplyr::left_join(reverse_name_fallback, by = "trait_id") |>
  dplyr::rename(fallback_name_rev = fallback_name) |>
  dplyr::mutate(
    trait_short = dplyr::coalesce(trait_short, fallback_name_fwd, fallback_name_rev, trait_id),
    trait_long  = dplyr::coalesce(trait_long,  fallback_name_fwd, fallback_name_rev, trait_id)
  ) |>
  dplyr::select(trait_id, trait_short, trait_long)

forward_plot <- forward_ivw |>
  dplyr::filter(trait_id %in% common_ids) |>
  dplyr::left_join(trait_lookup, by = "trait_id") |>
  dplyr::mutate(
    pair_id      = trait_id,
    pair_label   = if (use_short_labels) trait_short else trait_long,
    direction    = "Forward",
    exposure_lbl = "GERD",
    outcome_lbl  = if (use_short_labels) trait_short else trait_long
  ) |>
  dplyr::select(pair_id, pair_label, direction, exposure_lbl, outcome_lbl,
                nsnp = nsnp_final, b, se, pval, lo_ci, up_ci, or)

reverse_plot <- reverse_ivw |>
  dplyr::filter(trait_id %in% common_ids) |>
  dplyr::left_join(trait_lookup, by = "trait_id") |>
  dplyr::mutate(
    pair_id      = trait_id,
    pair_label   = if (use_short_labels) trait_short else trait_long,
    direction    = "Reverse",
    exposure_lbl = if (use_short_labels) trait_short else trait_long,
    outcome_lbl  = "GERD"
  ) |>
  dplyr::select(pair_id, pair_label, direction, exposure_lbl, outcome_lbl,
                nsnp = nsnp_final, b, se, pval, lo_ci, up_ci, or)

plot_df <- dplyr::bind_rows(forward_plot, reverse_plot) |>
  dplyr::mutate(
    pair_rank = match(pair_id, id_order),
    dir_rank  = ifelse(direction == "Forward", 1L, 2L)
  ) |>
  dplyr::arrange(pair_rank, dir_rank)

plot_df <- plot_df |>
  dplyr::group_by(direction) |>
  dplyr::mutate(fdr = p.adjust(pval, method = "BH")) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    sig = if (tolower(star_mode) == "fdr") fdr < 0.05 else pval < 0.05,
    y   = rev(seq_len(dplyr::n()))
  )

plot_df <- compute_effect_columns(plot_df, effect_scale = effect_scale)
plot_df$p_text <- format_pval(plot_df$pval)
plot_df$nsnp_text <- ifelse(is.na(plot_df$nsnp), "NA", as.character(as.integer(round(plot_df$nsnp))))
plot_df$colour_label <- dplyr::coalesce(unname(trait_abbr_map[plot_df$pair_id]), plot_df$pair_id)

# -----------------------------
# 8) Axis limits and separators
# -----------------------------
if (tolower(effect_scale) == "or") {
  x_vals <- c(plot_df$ci_low, plot_df$ci_high, 1)
  x_rng  <- range(x_vals, na.rm = TRUE)
  x_pad  <- max(0.03, 0.08 * diff(x_rng))
  xlim_vec <- c(max(0, x_rng[1] - x_pad), x_rng[2] + x_pad)
  ref_line <- 1
  x_lab <- "Effect size (OR)"
  estimate_header <- "OR (95% CI)"
} else {
  x_vals <- c(plot_df$ci_low, plot_df$ci_high, 0)
  x_rng  <- range(x_vals, na.rm = TRUE)
  x_pad  <- max(0.04, 0.08 * diff(x_rng))
  xlim_vec <- c(x_rng[1] - x_pad, x_rng[2] + x_pad)
  ref_line <- 0
  x_lab <- expression(beta ~ " (95% CI)")
  estimate_header <- "beta (95% CI)"
}

plot_df <- plot_df |>
  dplyr::mutate(
    star_x = ifelse(
      effect >= ref_line,
      pmin(ci_high + 0.03 * diff(xlim_vec), xlim_vec[2] - 0.01 * diff(xlim_vec)),
      pmax(ci_low  - 0.03 * diff(xlim_vec), xlim_vec[1] + 0.01 * diff(xlim_vec))
    )
  )

separator_y <- plot_df |>
  dplyr::group_by(pair_rank) |>
  dplyr::summarise(y_sep = min(y) - 0.5, .groups = "drop") |>
  dplyr::filter(y_sep > min(plot_df$y)) |>
  dplyr::pull(y_sep)

header_y  <- max(plot_df$y) + 0.8
plot_ylim <- c(min(plot_df$y) - 0.5, header_y + 0.25)

# -----------------------------
# 9) Panels
# -----------------------------
left_panel <- ggplot(plot_df, aes(y = y)) +
  geom_text(aes(x = 0.00, label = exposure_lbl), hjust = 0, size = 4.0) +
  geom_text(aes(x = 1.85, label = outcome_lbl),  hjust = 0, size = 4.0) +
  geom_text(aes(x = 4.15, label = nsnp_text), hjust = 1, size = 4.0) +
  geom_text(aes(x = 5.95, label = table_estimate), hjust = 1, size = 4.0) +
  geom_text(aes(x = 7.75, label = p_text), hjust = 1, size = 4.0) +
  annotate("text", x = 0.00, y = header_y, label = "Exposure", hjust = 0, fontface = "bold", size = 4.3) +
  annotate("text", x = 1.85, y = header_y, label = "Outcome", hjust = 0, fontface = "bold", size = 4.3) +
  annotate("text", x = 4.15, y = header_y, label = "SNP", hjust = 1, fontface = "bold", size = 4.3) +
  annotate("text", x = 5.95, y = header_y, label = estimate_header, hjust = 1, fontface = "bold", size = 4.3) +
  annotate("text", x = 7.75, y = header_y, label = "P value", hjust = 1, fontface = "bold", size = 4.3) +
  geom_hline(yintercept = separator_y, colour = "grey70", linewidth = 0.55) +
  annotate("segment", x = 0.00, xend = 7.75, y = header_y - 0.35, yend = header_y - 0.35, linewidth = 0.7) +
  scale_x_continuous(limits = c(0, 7.95), expand = c(0, 0)) +
  scale_y_continuous(limits = plot_ylim, expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(plot.margin = margin(5.5, 4, 5.5, 5.5))

forest_panel <- ggplot(plot_df, aes(y = y, colour = pair_id)) +
  geom_vline(xintercept = ref_line, colour = "grey45", linewidth = 0.7) +
  geom_hline(yintercept = separator_y, colour = "grey70", linewidth = 0.55) +
  geom_segment(aes(x = ci_low, xend = ci_high, yend = y), linewidth = 0.75) +
  geom_segment(aes(x = ci_low, xend = ci_low, y = y - 0.15, yend = y + 0.15), linewidth = 0.65) +
  geom_segment(aes(x = ci_high, xend = ci_high, y = y - 0.15, yend = y + 0.15), linewidth = 0.65) +
  geom_point(aes(x = effect), size = 2.9) +
  geom_text(
    data = dplyr::filter(plot_df, sig),
    aes(x = star_x, y = y, label = "*"),
    inherit.aes = FALSE,
    colour = "firebrick",
    fontface = "bold",
    size = 5.0
  ) +
  scale_colour_manual(
    values = trait_colour_map,
    breaks = id_order,
    labels = unname(trait_abbr_map[id_order]),
    drop = FALSE
  ) +
  scale_x_continuous(limits = xlim_vec, breaks = pretty(xlim_vec, n = 6)) +
  scale_y_continuous(limits = plot_ylim, expand = c(0, 0)) +
  labs(x = x_lab, y = NULL, colour = "Disorder") +
  theme_classic(base_size = 13) +
  theme(
    legend.position = if (show_disorder_legend) "right" else "none",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 4)
  )

final_plot <- left_panel + forest_panel +
  patchwork::plot_layout(widths = c(8.1, 3.6))

# -----------------------------
# 10) Save outputs
# -----------------------------
utils::write.csv(plot_df, file.path(outdir, "bidirectional_MR_plot_data.csv"), row.names = FALSE)
utils::write.csv(trait_lookup, file.path(outdir, "bidirectional_MR_trait_lookup.csv"), row.names = FALSE)

fig_height <- max(8.8, 0.42 * nrow(plot_df) + 1.6)

ggsave(
  filename = file.path(outdir, "bidirectional_MR_example_style_OR_P_table.png"),
  plot = final_plot,
  width = 15.8,
  height = fig_height,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = file.path(outdir, "bidirectional_MR_example_style_OR_P_table.pdf"),
  plot = final_plot,
  width = 15.8,
  height = fig_height,
  bg = "white"
)

caption_lines <- c(
  "Figure X. Bidirectional Mendelian randomization between GERD and psychiatric outcomes.",
  if (tolower(effect_scale) == "or") {
    "Data are shown as IVW odds ratios with 95% confidence intervals; corresponding P values are listed in the table columns."
  } else {
    "Data are shown as IVW beta estimates with 95% confidence intervals; corresponding P values are listed in the table columns."
  },
  if (tolower(star_mode) == "fdr") {
    "Rows marked with a red asterisk meet FDR < 0.05."
  } else {
    "Rows marked with a red asterisk have nominal P < 0.05."
  },
  "Each psychiatric trait is assigned a unique colour that is shared by its forward and reverse MR rows.",
  "Trait abbreviations and long names follow the user-provided DGWAS mapping."
)
writeLines(caption_lines, file.path(outdir, "bidirectional_MR_caption_OR_P_table.txt"))

print(final_plot)
message("Done. Files saved to: ", outdir)
