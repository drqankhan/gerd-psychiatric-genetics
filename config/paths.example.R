# Copy this file to config/paths.local.R and edit it. The local file is gitignored.
# Use forward slashes even on Windows. The original source files are read-only.
study_paths <- list(
  article_root = "C:/path/to/Reconstruction the article",
  eps_root = "C:/path/to/Epidemiology and Psychiatric Sciences",
  figures_root = "C:/path/to/Final article/Figures",
  initial_draft_root = "C:/path/to/Initial Draft",
  z_data_root = "Z:/cxh",
  gtex_root = "Z:/Kahn",
  ukb_raw_root = "C:/path/to/UK Biobank raw data",
  original_figure3a = "01_Source_Data/Reported_results/figure3a_original.csv",
  original_figure5de = "C:/path/to/Figure6d_6e_source_data.xlsx",
  original_coloc_root = "C:/path/to/Coloc/result1",
  original_mtag = c(
    `DGWAS-5560` = "C:/path/to/DGWAS-5560_trait_2.txt",
    `DGWAS-4096` = "",  # Missing: add its historical trait_2 file if recovered.
    `DGWAS-7100` = ""   # Missing: add its historical trait_2 file if recovered.
  ),
  output_root = "08_Results/generated"
)
