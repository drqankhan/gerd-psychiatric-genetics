# Local-only checks against original aggregate source files, no UKB participant data.
source("02_Data_Processing/02_extract_reported_figures.R"); source("02_Data_Processing/03_extract_reported_genetics.R"); source("04_Main_Figures/32_historical_mtag_summary.R")
paths <- read_study_config()
if (!file.exists(paths$original_figure3a) || !file.exists(paths$original_figure5de) || !dir.exists(paths$original_coloc_root)) stop("Original aggregate inputs are not configured.", call. = FALSE)
tmp <- tempfile("original-source-check-"); dir.create(tmp)
extract_original_figure_data(paths, tmp); extract_original_global_genetics(paths, tmp)
for (n in c("figure3a_original.csv", "figure4_original_global.csv", "figure4_original_heritability.csv", "figure5d_original.csv", "figure5e_original.csv", "figure5f_original_summary.csv")) {
  a <- read.csv(file.path(tmp, n), check.names = FALSE, stringsAsFactors = FALSE)
  b <- read.csv(file.path("01_Source_Data/Reported_results", n), check.names = FALSE, stringsAsFactors = FALSE)
  if (!isTRUE(all.equal(a, b, tolerance = 1e-12, check.attributes = TRUE))) stop("Aggregate source mismatch: ", n, call. = FALSE)
}
source("02_Data_Processing/06_extract_original_figure2.R")
cohort_extract <- file.path(tmp, "figure2_original.csv")
extract_original_figure2(output_file = cohort_extract)
a2 <- read.csv(cohort_extract, check.names = FALSE, stringsAsFactors = FALSE)
b2 <- read.csv("01_Source_Data/Reported_results/figure2_original.csv", check.names = FALSE, stringsAsFactors = FALSE)
if (!isTRUE(all.equal(a2, b2, tolerance = 1e-12, check.attributes = TRUE))) stop("Aggregate Figure 2 source mismatch.", call. = FALSE)
if (!nzchar(paths$original_mtag[["DGWAS-5560"]]) || !file.exists(paths$original_mtag[["DGWAS-5560"]])) stop("Original depression MTAG output not configured.", call. = FALSE)
s <- summarise_historical_mtag(paths$original_mtag[["DGWAS-5560"]], "DGWAS-5560")$summary
s2 <- summarise_historical_mtag(paths$original_mtag[["DGWAS-5560"]], "DGWAS-5560", recover_zero_p = TRUE)$summary
stopifnot(s$gwas_leads_500kb == 14L, s$mtag_leads_500kb == 58L, s$originally_zero_p == 3L, s2$mtag_leads_500kb == 59L)
cat("PASS: seven aggregate tables match local source; original depression MTAG 14/58 and zero-P sensitivity 59.\n")
