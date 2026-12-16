
# ============================================================
# UK Biobank Cox analysis: baseline GERD -> incident psychiatric outcomes
# Full covariate-adjusted models requested by user
# Primary outcomes:
#   1) Anxiety disorders = F40/F41
#   2) MDD (ICD-10) = F32/F33
#   3) Mood disorders = F30-F39
#   4) Sleep disorder = G47
#   5) Somatoform disorder = F45
#   6) Substance use = F10-F19
#   7) Any mental disorder = F00-F99
#
# Baseline = assessment-centre date
# Exposure = GERD at baseline (K21 date on/before baseline)
# Outcome = first ICD date after baseline
# Censoring = earliest of death, lost to follow-up, admin end date
# ============================================================

rm(list = ls())
gc()
options(stringsAsFactors = FALSE, scipen = 999)

# ----------------------------
# 0) User settings
# ----------------------------
base_path <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Final article/ICD-10 codes data"
ADMIN_END_DATE <- as.Date("2022-12-19")

# ----------------------------
# 1) Packages
# ----------------------------
required_pkgs <- c("readxl", "survival")
installed <- rownames(installed.packages())
to_install <- setdiff(required_pkgs, installed)
if (length(to_install) > 0) install.packages(to_install, dependencies = TRUE)

library(readxl)
library(survival)

# ----------------------------
# 2) Helper functions
# ----------------------------
find_input_file <- function(folder, stem) {
  files <- list.files(folder, full.names = TRUE)
  b <- basename(files)
  target <- grepl(paste0("^", stem, "\\.(csv|CSV|xlsx|XLSX|xls|XLS)$"), b)
  hits <- files[target]
  if (length(hits) == 0) stop("Could not find file for: ", stem, " in folder: ", folder)
  if (length(hits) > 1) message("Multiple files found for ", stem, ". Using: ", basename(hits[1]))
  hits[1]
}

read_any <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext == "csv") {
    return(read.csv(path, check.names = FALSE))
  }
  if (ext %in% c("xlsx", "xls")) {
    return(as.data.frame(read_excel(path, sheet = 1, .name_repair = "minimal"), check.names = FALSE))
  }
  stop("Unsupported file type: ", path)
}

coerce_to_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, c("POSIXct", "POSIXt"))) return(as.Date(x))
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))

  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "NaN", "NULL", "<NA>")] <- NA

  out <- as.Date(rep(NA_character_, length(x)))
  if (all(is.na(x))) return(out)

  formats <- c("%Y-%m-%d", "%d/%m/%Y", "%m/%d/%Y", "%Y/%m/%d", "%d-%m-%Y", "%m-%d-%Y")
  remaining <- rep(TRUE, length(x))
  for (fmt in formats) {
    idx <- remaining & !is.na(x)
    if (!any(idx)) break
    parsed <- as.Date(x[idx], format = fmt)
    good <- !is.na(parsed)
    if (any(good)) {
      out_idx <- which(idx)[good]
      out[out_idx] <- parsed[good]
      remaining[out_idx] <- FALSE
    }
  }
  out
}

first_nonmissing_date <- function(...) {
  xs <- list(...)
  if (length(xs) == 1 && is.list(xs[[1]]) && !inherits(xs[[1]], "Date")) xs <- xs[[1]]
  if (length(xs) == 0) return(as.Date(rep(NA, 0)))
  mats <- lapply(xs, function(v) as.numeric(coerce_to_date(v)))
  mat <- do.call(cbind, mats)
  if (is.null(dim(mat))) mat <- matrix(mat, ncol = 1)
  mat[is.na(mat)] <- Inf
  mins <- apply(mat, 1, min)
  mins[is.infinite(mins)] <- NA_real_
  as.Date(mins, origin = "1970-01-01")
}

safe_as_numeric <- function(x) {
  if (is.numeric(x)) return(x)
  suppressWarnings(as.numeric(as.character(x)))
}

require_cols <- function(df, cols, df_name) {
  miss <- setdiff(cols, names(df))
  if (length(miss) > 0) {
    stop("Missing required columns in ", df_name, ":\n", paste(miss, collapse = "\n"))
  }
}

find_code_col <- function(df_names, code) {
  pattern <- paste0("^Date ", code, " first reported")
  hits <- grep(pattern, df_names, value = TRUE)
  if (length(hits) == 0) return(NA_character_)
  hits[1]
}

get_code_date <- function(df, code) {
  nm <- find_code_col(names(df), code)
  if (is.na(nm)) return(rep(as.Date(NA), nrow(df)))
  coerce_to_date(df[[nm]])
}

get_earliest_by_codes <- function(df, codes) {
  cols <- lapply(codes, function(cd) get_code_date(df, cd))
  first_nonmissing_date(cols)
}

# ----------------------------
# 3) Locate and read input files
# ----------------------------
if (!dir.exists(base_path)) stop("Folder does not exist: ", base_path)

file_table  <- find_input_file(base_path, "table_data_modified")
file_mental <- find_input_file(base_path, "mental_first_occurrence")

cat("Reading files...\n")
cat("  table file : ", file_table, "\n", sep = "")
cat("  mental file: ", file_mental, "\n", sep = "")

table_df  <- read_any(file_table)
mental_df <- read_any(file_mental)

# ----------------------------
# 4) Validate required columns
# ----------------------------
id_col        <- "Participant ID"
baseline_col  <- "Date of attending assessment centre | Instance 0"
death_col     <- "Date of death | Instance 0"
ltfu_col      <- "Date lost to-follow-up"
if (!(ltfu_col %in% names(table_df))) {
  ltfu_col <- "Date lost to follow-up"
}
sex_col       <- "Sex"
age_col       <- "Age when attended assessment centre | Instance 0"
bmi_col       <- "Body mass index (BMI) | Instance 0"
smoking_col   <- "Smoking status | Instance 0"
alcohol_col   <- "Alcohol drinker status | Instance 0"
ethnicity_col <- "Ethnic background | Instance 0"
qual_col      <- "Qualifications | Instance 0"
townsend_col  <- "Townsend deprivation index at recruitment"

table_required <- c(id_col, baseline_col, death_col, ltfu_col)
mental_required <- c(id_col)

require_cols(table_df, table_required, "table_data_modified")
require_cols(mental_df, mental_required, "mental_first_occurrence")

# Ensure key ICD columns exist
required_codes <- c("K21", "F32", "F33", "F40", "F41", "F45", "G47")
missing_code_cols <- required_codes[is.na(sapply(required_codes, function(cd) find_code_col(names(mental_df), cd)))]
if (length(missing_code_cols) > 0) {
  stop("Missing required psychiatric/GERD first-occurrence columns for codes:\n", paste(missing_code_cols, collapse = ", "))
}

# ----------------------------
# 5) Keep only columns needed
# ----------------------------
keep_table <- unique(c(
  id_col, baseline_col, death_col, ltfu_col,
  sex_col, age_col, bmi_col, smoking_col, alcohol_col,
  ethnicity_col, qual_col, townsend_col
))
keep_table <- keep_table[keep_table %in% names(table_df)]
table_sub <- table_df[, keep_table, drop = FALSE]

mental_codes_to_keep <- c("K21", paste0("F", c(sprintf("%02d", c(0:79, 80:99)))), "G47")
mental_cols_keep <- c(id_col, unique(na.omit(sapply(mental_codes_to_keep, function(cd) find_code_col(names(mental_df), cd)))))
mental_sub <- mental_df[, mental_cols_keep, drop = FALSE]

# Standardize ID type
table_sub[[id_col]]  <- as.character(table_sub[[id_col]])
mental_sub[[id_col]] <- as.character(mental_sub[[id_col]])

# Merge
ukb <- merge(table_sub, mental_sub, by = id_col, all.x = TRUE, sort = FALSE)

# ----------------------------
# 6) Build clean working dataset with simple names
# ----------------------------
analysis_df <- data.frame(
  participant_id = as.character(ukb[[id_col]]),
  baseline_date  = coerce_to_date(ukb[[baseline_col]]),
  death_date     = coerce_to_date(ukb[[death_col]]),
  ltfu_date      = coerce_to_date(ukb[[ltfu_col]]),
  sex            = if (sex_col %in% names(ukb)) ukb[[sex_col]] else NA,
  age_baseline   = if (age_col %in% names(ukb)) safe_as_numeric(ukb[[age_col]]) else NA_real_,
  bmi            = if (bmi_col %in% names(ukb)) safe_as_numeric(ukb[[bmi_col]]) else NA_real_,
  smoking_status = if (smoking_col %in% names(ukb)) ukb[[smoking_col]] else NA,
  alcohol_status = if (alcohol_col %in% names(ukb)) ukb[[alcohol_col]] else NA,
  ethnicity      = if (ethnicity_col %in% names(ukb)) ukb[[ethnicity_col]] else NA,
  qualification  = if (qual_col %in% names(ukb)) ukb[[qual_col]] else NA,
  townsend_index = if (townsend_col %in% names(ukb)) safe_as_numeric(ukb[[townsend_col]]) else NA_real_,
  stringsAsFactors = FALSE
)

# GERD exposure date
analysis_df$gerd_date <- get_code_date(ukb, "K21")

# Primary outcome dates
analysis_df$anxiety_date         <- get_earliest_by_codes(ukb, c("F40", "F41"))
analysis_df$mdd_date             <- get_earliest_by_codes(ukb, c("F32", "F33"))
analysis_df$mood_disorder_date   <- get_earliest_by_codes(ukb, paste0("F", sprintf("%02d", 30:39)))
analysis_df$sleep_disorder_date  <- get_code_date(ukb, "G47")
analysis_df$somatoform_date      <- get_code_date(ukb, "F45")
analysis_df$substance_use_date   <- get_earliest_by_codes(ukb, paste0("F", sprintf("%02d", 10:19)))
analysis_df$any_mental_date      <- get_earliest_by_codes(ukb, paste0("F", sprintf("%02d", c(0:79,80:99))))

# Baseline GERD exposure
analysis_df$gerd_baseline <- !is.na(analysis_df$gerd_date) &
  !is.na(analysis_df$baseline_date) &
  analysis_df$gerd_date <= analysis_df$baseline_date

# ----------------------------
# 7) Save extracted working table
# ----------------------------
out_dir <- file.path(base_path, "ukb_gerd_primary_outcomes_cox_outputs")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
write.csv(analysis_df, file.path(out_dir, "01_full_extracted_working_table_primary_outcomes.csv"), row.names = FALSE)

# ----------------------------
# 8) Outcome definitions
# ----------------------------
outcome_defs <- data.frame(
  outcome_name = c(
    "Anxiety disorders",
    "MDD (ICD-10)",
    "Mood disorders",
    "Sleep disorder",
    "Somatoform disorder",
    "Substance use",
    "Any mental disorder"
  ),
  outcome_var = c(
    "anxiety_date",
    "mdd_date",
    "mood_disorder_date",
    "sleep_disorder_date",
    "somatoform_date",
    "substance_use_date",
    "any_mental_date"
  ),
  icd_codes = c(
    "F40/F41",
    "F32/F33",
    "F30-F39",
    "G47",
    "F45",
    "F10-F19",
    "F00-F99"
  ),
  stringsAsFactors = FALSE
)

# ----------------------------
# 9) Run outcome-specific Cox models
# ----------------------------
qc_list <- list()
cox_rows <- list()

for (i in seq_len(nrow(outcome_defs))) {
  outcome_name <- outcome_defs$outcome_name[i]
  outcome_var  <- outcome_defs$outcome_var[i]
  icd_codes    <- outcome_defs$icd_codes[i]

  dat <- analysis_df

  # Outcome-specific prevalent and incident definitions
  outcome_date <- dat[[outcome_var]]
  dat$prevalent_at_baseline <- !is.na(outcome_date) &
    !is.na(dat$baseline_date) &
    outcome_date <= dat$baseline_date

  dat$incident_date <- rep(as.Date(NA), nrow(dat))
  incident_idx <- !is.na(outcome_date) &
    !is.na(dat$baseline_date) &
    outcome_date > dat$baseline_date
  dat$incident_date[incident_idx] <- outcome_date[incident_idx]

  # Restrict to participants with baseline date
  dat <- dat[!is.na(dat$baseline_date), , drop = FALSE]

  # Exclude prevalent baseline cases
  n_prevalent_excluded <- sum(dat$prevalent_at_baseline, na.rm = TRUE)
  dat <- dat[!dat$prevalent_at_baseline, , drop = FALSE]

  # Censoring
  dat$admin_end_date <- ADMIN_END_DATE
  dat$non_event_censor_date <- first_nonmissing_date(dat$death_date, dat$ltfu_date, dat$admin_end_date)
  dat$event <- !is.na(dat$incident_date) &
    !is.na(dat$non_event_censor_date) &
    dat$incident_date <= dat$non_event_censor_date
  dat$analysis_end_date <- dat$non_event_censor_date
  dat$analysis_end_date[dat$event] <- dat$incident_date[dat$event]
  dat$time_days <- as.numeric(dat$analysis_end_date - dat$baseline_date)
  dat$time_years <- dat$time_days / 365.25

  # Keep valid follow-up
  dat <- dat[!is.na(dat$time_days) & dat$time_days > 0, , drop = FALSE]

  # Recode exposure and covariates
  dat$gerd_baseline <- factor(ifelse(dat$gerd_baseline, "GERD", "No GERD"), levels = c("No GERD", "GERD"))
  if (!all(is.na(dat$sex))) dat$sex <- factor(dat$sex)
  if (!all(is.na(dat$smoking_status))) dat$smoking_status <- factor(dat$smoking_status)
  if (!all(is.na(dat$alcohol_status))) dat$alcohol_status <- factor(dat$alcohol_status)
  if (!all(is.na(dat$ethnicity))) dat$ethnicity <- factor(dat$ethnicity)
  if (!all(is.na(dat$qualification))) dat$qualification <- factor(dat$qualification)

  # Save outcome-specific dataset
  safe_stub <- gsub("[^A-Za-z0-9]+", "_", tolower(outcome_name))
  write.csv(dat, file.path(out_dir, paste0("dataset_", safe_stub, ".csv")), row.names = FALSE)

  # QC summary for this outcome
  qc_list[[length(qc_list) + 1]] <- data.frame(
    outcome = outcome_name,
    icd_codes = icd_codes,
    metric = c(
      "N with baseline date",
      "N excluded as prevalent at baseline",
      "N in final dataset",
      "N GERD at baseline in final dataset",
      "N No GERD at baseline in final dataset",
      "N incident events",
      "N censored",
      "Min follow-up days",
      "Median follow-up days",
      "Max follow-up days"
    ),
    value = c(
      sum(!is.na(analysis_df$baseline_date)),
      n_prevalent_excluded,
      nrow(dat),
      sum(dat$gerd_baseline == "GERD", na.rm = TRUE),
      sum(dat$gerd_baseline == "No GERD", na.rm = TRUE),
      sum(dat$event, na.rm = TRUE),
      sum(!dat$event, na.rm = TRUE),
      if (nrow(dat) > 0) min(dat$time_days, na.rm = TRUE) else NA,
      if (nrow(dat) > 0) median(dat$time_days, na.rm = TRUE) else NA,
      if (nrow(dat) > 0) max(dat$time_days, na.rm = TRUE) else NA
    ),
    stringsAsFactors = FALSE
  )

  # Initialize result rows with same columns
  add_result <- function(model_name, hr=NA, lcl=NA, ucl=NA, p=NA, n=NA, events=NA, covars=NA_character_) {
    data.frame(
      outcome = outcome_name,
      icd_codes = icd_codes,
      model = model_name,
      term = "GERD at baseline vs No GERD",
      hr = hr,
      lcl = lcl,
      ucl = ucl,
      p_value = p,
      n = n,
      events = events,
      covariates = covars,
      stringsAsFactors = FALSE
    )
  }

  # Skip model fitting if not enough information
  if (nrow(dat) == 0 || length(unique(dat$gerd_baseline)) < 2 || sum(dat$event, na.rm = TRUE) == 0) {
    cox_rows[[length(cox_rows) + 1]] <- add_result("Unadjusted")
    cox_rows[[length(cox_rows) + 1]] <- add_result("Adjusted", covars = "sex; age_baseline; bmi; smoking_status; alcohol_status; ethnicity; qualification; townsend_index")
    next
  }

  # Unadjusted
  fit_unadj <- try(coxph(Surv(time_days, event) ~ gerd_baseline, data = dat, x = TRUE), silent = TRUE)
  if (!inherits(fit_unadj, "try-error")) {
    s_unadj <- summary(fit_unadj)
    idx <- grep("gerd_baselineGERD", rownames(s_unadj$coefficients), fixed = TRUE)
    if (length(idx) == 1) {
      cox_rows[[length(cox_rows) + 1]] <- add_result(
        "Unadjusted",
        hr = s_unadj$conf.int[idx, "exp(coef)"],
        lcl = s_unadj$conf.int[idx, "lower .95"],
        ucl = s_unadj$conf.int[idx, "upper .95"],
        p = s_unadj$coefficients[idx, "Pr(>|z|)"],
        n = s_unadj$n,
        events = s_unadj$nevent,
        covars = NA_character_
      )
    } else {
      cox_rows[[length(cox_rows) + 1]] <- add_result("Unadjusted")
    }
  } else {
    cox_rows[[length(cox_rows) + 1]] <- add_result("Unadjusted")
  }

  # Full adjusted model requested by user
  candidate_covs <- c("sex", "age_baseline", "bmi", "smoking_status", "alcohol_status", "ethnicity", "qualification", "townsend_index")
  usable_covs <- candidate_covs[sapply(candidate_covs, function(v) {
    x <- dat[[v]]
    sum(!is.na(x)) > 0 && length(unique(x[!is.na(x)])) > 1
  })]

  if (length(usable_covs) > 0) {
    complete_vars <- c("time_days", "event", "gerd_baseline", usable_covs)
    dat_adj <- dat[complete.cases(dat[, complete_vars, drop = FALSE]), , drop = FALSE]

    if (nrow(dat_adj) > 0 && length(unique(dat_adj$gerd_baseline)) > 1 && sum(dat_adj$event, na.rm = TRUE) > 0) {
      fml <- as.formula(paste("Surv(time_days, event) ~ gerd_baseline +", paste(usable_covs, collapse = " + ")))
      fit_adj <- try(coxph(fml, data = dat_adj, x = TRUE), silent = TRUE)

      if (!inherits(fit_adj, "try-error")) {
        s_adj <- summary(fit_adj)
        idx <- grep("gerd_baselineGERD", rownames(s_adj$coefficients), fixed = TRUE)
        if (length(idx) == 1) {
          cox_rows[[length(cox_rows) + 1]] <- add_result(
            "Adjusted",
            hr = s_adj$conf.int[idx, "exp(coef)"],
            lcl = s_adj$conf.int[idx, "lower .95"],
            ucl = s_adj$conf.int[idx, "upper .95"],
            p = s_adj$coefficients[idx, "Pr(>|z|)"],
            n = s_adj$n,
            events = s_adj$nevent,
            covars = paste(usable_covs, collapse = "; ")
          )
        } else {
          cox_rows[[length(cox_rows) + 1]] <- add_result("Adjusted", covars = paste(usable_covs, collapse = "; "))
        }
      } else {
        cox_rows[[length(cox_rows) + 1]] <- add_result("Adjusted", covars = paste(usable_covs, collapse = "; "))
      }
    } else {
      cox_rows[[length(cox_rows) + 1]] <- add_result("Adjusted", covars = paste(usable_covs, collapse = "; "))
    }
  } else {
    cox_rows[[length(cox_rows) + 1]] <- add_result("Adjusted", covars = NA_character_)
  }
}

qc_results <- do.call(rbind, qc_list)
cox_results <- do.call(rbind, cox_rows)

# ----------------------------
# 10) Save summary outputs
# ----------------------------
write.csv(outcome_defs, file.path(out_dir, "02_outcome_definitions_primary.csv"), row.names = FALSE)
write.csv(qc_results,   file.path(out_dir, "03_qc_summary_all_primary_outcomes.csv"), row.names = FALSE)
write.csv(cox_results,  file.path(out_dir, "04_cox_results_all_primary_outcomes.csv"), row.names = FALSE)

cat("\nUKB primary-outcome extraction and Cox analyses completed.\n")
cat("Outputs saved to: ", out_dir, "\n", sep = "")
cat("\nQC summary (first rows):\n")
print(head(qc_results, 20))
cat("\nCox results:\n")
print(cox_results)
