Sys.setenv(LANGUAGE = "en")
# ============================================================
# STEP 1: Load UKB files and prepare dates/IDs
# ============================================================

rm(list = ls())
gc()
options(stringsAsFactors = FALSE, scipen = 999)

# ----------------------------
# 1) Packages
# ----------------------------
required_pkgs <- c("data.table")
installed <- rownames(installed.packages())
to_install <- setdiff(required_pkgs, installed)
if (length(to_install) > 0) install.packages(to_install)

library(data.table)

# ----------------------------
# 2) File paths
# ----------------------------
base_path <- "C:/Users/drqan/Desktop/CQMU/Chen Xiaohui Article/Final article/ICD-10 codes data"

# Check what files are in the folder
print(list.files(base_path))

# Expected files from your zip
file_table  <- file.path(base_path, "table_data_modified.csv")
file_mental <- file.path(base_path, "mental_first_occurrence.csv")

# Stop if files are missing
if (!file.exists(file_table)) {
  stop("table_data_modified.csv not found in: ", base_path)
}
if (!file.exists(file_mental)) {
  stop("mental_first_occurrence.csv not found in: ", base_path)
}

# ----------------------------
# 3) Read files
# ----------------------------
table_df  <- fread(file_table,  check.names = FALSE)
mental_df <- fread(file_mental, check.names = FALSE)

# Preview
cat("\n--- table_data_modified.csv dimensions ---\n")
print(dim(table_df))

cat("\n--- mental_first_occurrence.csv dimensions ---\n")
print(dim(mental_df))

cat("\n--- table_data_modified.csv names ---\n")
print(names(table_df))

cat("\n--- mental_first_occurrence.csv names ---\n")
print(names(mental_df))

# ----------------------------
# 4) Check ID column
# ----------------------------
id_col <- "Participant ID"

if (!(id_col %in% names(table_df))) {
  stop("ID column 'Participant ID' not found in table_data_modified.csv")
}
if (!(id_col %in% names(mental_df))) {
  stop("ID column 'Participant ID' not found in mental_first_occurrence.csv")
}

# Make sure ID is character in both files
table_df[[id_col]]  <- as.character(table_df[[id_col]])
mental_df[[id_col]] <- as.character(mental_df[[id_col]])

# Remove duplicate IDs if present
if (anyDuplicated(table_df[[id_col]]) > 0) {
  warning("Duplicate Participant ID values found in table_data_modified.csv")
}
if (anyDuplicated(mental_df[[id_col]]) > 0) {
  warning("Duplicate Participant ID values found in mental_first_occurrence.csv")
}

# ----------------------------
# 5) Identify key date columns
# ----------------------------
baseline_col <- "Date of attending assessment centre | Instance 0"
death_col    <- "Date of death | Instance 0"
ltfu_col     <- "Date lost to follow-up"

required_table_cols <- c(id_col, baseline_col, death_col, ltfu_col)
missing_table_cols <- setdiff(required_table_cols, names(table_df))

if (length(missing_table_cols) > 0) {
  stop("Missing required columns in table_data_modified.csv:\n",
       paste(missing_table_cols, collapse = "\n"))
}

# ----------------------------
# 6) Convert all likely date columns to Date
# ----------------------------
# Helper: safely convert character columns to Date
to_date <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "NaN", "NULL")] <- NA
  as.Date(x)
}

# Convert key table dates
table_df[[baseline_col]] <- to_date(table_df[[baseline_col]])
table_df[[death_col]]    <- to_date(table_df[[death_col]])
table_df[[ltfu_col]]     <- to_date(table_df[[ltfu_col]])

# In mental_first_occurrence.csv, convert every column that looks like a date column
for (col in names(mental_df)) {
  if (col != id_col) {
    mental_df[[col]] <- to_date(mental_df[[col]])
  }
}

# ----------------------------
# 7) Merge files
# ----------------------------
ukb <- merge(
  table_df,
  mental_df,
  by = id_col,
  all.x = TRUE,
  sort = FALSE
)

cat("\n--- merged dataset dimensions ---\n")
print(dim(ukb))

# ----------------------------
# 8) Basic checks
# ----------------------------
cat("\n--- Missing baseline dates ---\n")
print(sum(is.na(ukb[[baseline_col]])))

cat("\n--- Baseline date range ---\n")
print(range(ukb[[baseline_col]], na.rm = TRUE))

cat("\n--- Death date range ---\n")
print(range(ukb[[death_col]], na.rm = TRUE))

cat("\n--- Lost-to-follow-up date range ---\n")
print(range(ukb[[ltfu_col]], na.rm = TRUE))

# ----------------------------
# 9) Save step-1 cleaned merged file
# ----------------------------
out_file <- file.path(base_path, "ukb_step1_merged_dates_checked.csv")
fwrite(ukb, out_file)

cat("\nStep 1 complete. Clean merged file saved to:\n", out_file, "\n")