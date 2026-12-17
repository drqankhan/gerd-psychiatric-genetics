# Original GERD–psychiatric-disorders article: research repository

This project organizes the available code and source records for the original article **“Integrative genetic analysis identifies shared loci and directional links between gastroesophageal reflux disease and psychiatric disorders.”** The supplied original figures and manuscript are the references. Original study files remain in their source folders and are not overwritten.

The repository is **a partial reconstruction**. Some original model drivers, inputs and supplementary version mappings are missing or unconfirmed. `Run_All.R` reports these stages explicitly and does not replace them with inferred or alternative analyses. See the [reproducibility report](09_Documentation/reproducibility_report.md) and [remaining issues](09_Documentation/reconstruction_register.md).

| Folder | Contents |
|---|---|
| `01_Source_Data` | Small original reported-value tables, a data manifest, and locally held restricted inputs ignored by Git. |
| `02_Data_Processing` | Path configuration, input checks and original-table extraction. |
| `03_Statistical_Analysis` | Historical-method helpers; final drivers are explicitly identified only where supported. |
| `04_Main_Figures` | R scripts for redraws from selected original results. |
| `05_Main_Tables` | Main-table source notes and original-summary checks. |
| `06_Supplementary_Figures` | Index to the separate original supplementary figure versions. |
| `07_Supplementary_Tables` | Index to the original supplementary workbooks and numbering. |
| `08_Results` | Locally generated, ignored run outputs and status reports. |
| `09_Documentation` | Artifact mappings, historical R snapshots, version evidence, tests and reproducibility records. Prior reconstruction audits are separate from the original workflow. |
| `config` | Portable example configuration; the user's actual paths remain local. |

## Run the available original workflow

1. Open `Original_article.Rproj` in RStudio. Copy `config/paths.example.R` to `config/paths.local.R` and set your original input locations using forward slashes. The user's existing local configuration already points to the supplied C: and Z: folders. The `Reported_results` paths are relative to the repository.
2. Install the packages required for the parts you use. Core redraws use base R; workbook and large-file work uses `readxl`, `data.table`, `R.utils`, and `digest`; the original MTAG plot also requires `dplyr`, `ggplot2`, `scales`, `tidyr`, and `patchwork`; historical MR uses `TwoSampleMR`. See [software and source data](09_Documentation/software_and_data.md). Previous checks used R 4.5.2; original historical versions are not all known. External LDSC, SUPERGNOVA, MTAG, PLINK and SMR tools are separate programs.
3. From the repository root, preview the execution order using `Rscript Run_All.R --plan`, then run `Rscript Run_All.R`. In RStudio you may instead run `source("Run_All.R"); run_all()`. The master runner does not install software or download data. Some archived original scripts include installation commands and must be inspected before use.

The runner checks configured input locations and redraws supported panels from reported values or configured MTAG files. It checks the recovered depression file against its historical checksum and labels the sleep/anxiety files as source-unverified if supplied; users must verify their provenance. It creates a new directory under `08_Results/generated/` containing `input_status.csv` and `execution_status.csv`. It returns status 2 from `Rscript` while original analysis stages remain unresolved. Redraws are not full model refits or exact composite-figure reproductions. The original Figure 3a supplied by the author differs from the reconciled manuscript's Figure 3a; both versions must remain distinct.

The supplied EPS manuscripts, figures and supplementary packages are indexed in [eps_source_manifest.csv](09_Documentation/eps_source_manifest.csv). Run `source("02_Data_Processing/07_validate_eps_sources.R"); validate_eps_sources()` in R to check local source files.

The original source-to-artifact mapping is in [main_artifact_mapping.csv](09_Documentation/main_artifact_mapping.csv). Supplementary figure and data mappings are in [supplementary_figure_map.csv](09_Documentation/supplementary_figure_map.csv) and [supplementary_data_map.csv](09_Documentation/supplementary_data_map.csv); matching titles do not prove the workbook versions are identical. The unaltered candidate historical scripts are content-hashed in [historical_code_manifest.csv](09_Documentation/historical_code_manifest.csv). Some are drafts, contain obsolete paths, install packages or clear the R environment; do not source them blindly.

## Testing and data restrictions

From the repository root run `Rscript 09_Documentation/Tests/test_core.R`, `Rscript 09_Documentation/Tests/test_original_mtag_adapter.R` and `Rscript 09_Documentation/Tests/test_mtag_acquisition.R`. These checks do not establish end-to-end reproduction. Full source comparisons require the author's local inputs. Original UK Biobank participant-level data, credentials, full GWAS and eQTL downloads are not published in the repository. FinnGen-derived summary extracts remain local under provider guidance; see the [source-data guide](09_Documentation/software_and_data.md).
