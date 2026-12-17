# Shared genetics of GERD and psychiatric disorders

This repository contains R scripts and reported-result tables for **“Integrative genetic analysis identifies shared loci and directional links between gastroesophageal reflux disease and psychiatric disorders.”** It covers the study's cohort, Mendelian randomisation, mediation, genetic-correlation, MTAG, fine-mapping, colocalisation, SMR and figure workflows.

## Repository contents

- `01_Source_Data/`: reported-result tables and the local input location.
- `02_Data_Processing/` and `03_Statistical_Analysis/`: input preparation and analysis helpers.
- `04_Main_Figures/`–`07_Supplementary_Tables/`: figure and table scripts and source indexes.
- `08_Results/`: local generated outputs.
- `09_Documentation/`: source mappings, archived R scripts, software details and reproducibility records.

The original EPS manuscript, figures and supplementary packages are indexed in [eps_source_manifest.csv](09_Documentation/eps_source_manifest.csv). Original source files remain in the author's folders.

## Running the code

Open `Original_article.Rproj` in RStudio, copy `config/paths.example.R` to `config/paths.local.R`, and configure the input paths. From the repository root, use:

```r
source("02_Data_Processing/07_validate_eps_sources.R")
validate_eps_sources()
source("Run_All.R")
run_all()
```

The master script saves output and an execution-status report in `08_Results/generated/`. It currently redraws selected figures from saved results; **the complete study has not yet been reproduced end to end**. See the [reproducibility report](09_Documentation/reproducibility_report.md) for the status of each component, [source mappings](09_Documentation/main_artifact_mapping.csv), and [software and data sources](09_Documentation/software_and_data.md).

UK Biobank individual-level data, full GWAS and eQTL downloads are not included. Historical scripts and local inputs should be inspected before use; they may have separate access conditions or dependencies.
