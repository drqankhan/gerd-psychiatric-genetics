# Original manuscript main-artifact mapping

This working inventory supports repository organization. Paths are source locations; source files were not moved or changed. `main_artifact_mapping.csv` records the reference figure/table, candidate source data and R script, file existence, script SHA-256, and status. Existence or a matching number does not by itself prove a candidate script generated the final figure. It is not a claim that the original article is fully reproducible.

## Figure 2 and Table 1: best-supported original sources

- The manuscript's embedded Figure 2 (`word/media/image2.png`) is byte-identical to both `Final article/Figures/Final main figures/Fig 2UKB-HR.png` and `Final article/ICD-10 codes data/ukb_gerd_primary_outcomes_cox_outputs/UKB-HR.png`: SHA-256 `8fc768b840babbc97fd18bd9e0502223f3755a99f440f4c9114ba8f4148d728a`.
- The 18 adjusted/unadjusted results are in `Final article/ICD-10 codes data/ukb_gerd_primary_outcomes_cox_outputs/04_cox_results_all_primary_outcomes_common_complete_case.xlsx`, SHA-256 `8727cc90b3db539493d0209682067d0a571d394cf6aef3d1c7206f49783f2210`. Anxiety has N 466,293, 24,508 events and adjusted HR 1.618702748, corresponding to the displayed 1.62. A prior historical refit recorded agreement for all 18 HR values within 1e-6. This is numerical model reproduction, not proof of cohort construction.
- `Final article/ICD-10 codes data/UKB baseline characteristics.xlsx`, SHA-256 `f01134e3a41e005f2a692bc59ebf7aa041ac210eaca8d1486a560760a66da07d`, contains the Table1 sheet. Its original sample counts and displayed age, BMI and sex values match Table 1 in the reconciled manuscript.

## Clinical script dependencies and important version distinctions

| Evidence order | File under `Final article/ICD-10 codes data/` | SHA-256 | Inputs and qualification |
|---|---|---|---|
| Candidate preprocessing, not proven upstream of final model | `Code ukb_step1_merged_dates_checked.R` | `a22662ca01332e10b1edfa3e0b9571255d0f7f38387b138a8b556117f88c61dd` | Reads local participant-level `table_data_modified.csv` and `mental_first_occurrence.csv`; creates `ukb_step1_merged_dates_checked.csv`. Do not publish these files. |
| Earlier candidate Cox analysis | `ukb_gerd_primary_outcomes_cox_all_covariates.R` | `42be62a7667dc85de5eebb8cb4ac7237e0c0e6a5181c355f641a8eed6e6cfa64` | Reads the same two raw CSV files directly; the `step1` file is not its declared input. Contains seven outcome definitions rather than the nine in the displayed original figure. Its exact relationship to the common-complete-case output is unproven. |
| Candidate original-style plot | `ukb_hr_forest_plot_nested_publication_ready_v2_fixed.R` | `eb7a3a66762978cd188e06f561ccee6e96fca8fc82b54c59fcc71a22ec72c4c9` | Supports nine outcomes; searches for `04_cox_results_all_primary_outcomes.csv` or `.xlsx` rather than the present common-complete-case-suffixed file. Its visible `Sig.` heading differs from the original figure's `p-value` heading, so exact plot-source lineage is unconfirmed. |
| Alternative plot candidate | `ukb_hr_forest_plot_both_models_article_palette_v2.R` | `43513c6a5c264edb7d7479e9c43e6fc50dbdb307d60f5e571518c4517751e225` | Also expects the unsuffixed results filename. It is a candidate, not confirmed as the final nine-outcome figure source. |

Do not treat the preprocessing and older Cox scripts as an established linear pipeline without finding the nine-outcome final code and verifying its actual input provenance. Script adaptation should not change model definitions just to force a target. Participant-level data and identifiers must remain within the authorized UK Biobank environment.

## Manuscript/figure versions that must remain distinct

1. `Manuscript_reconciled.docx` embeds `Figure_3a_reconciled.png` and reports forward ORs 1.142–1.324. The original figure supplied by the user and `bidirectional_MR_plot_data.csv` contain a different series (for example ANX-SC: 61 SNPs and OR 1.494576). The original figure and reconciled manuscript cannot be silently merged.
2. A candidate Figure 4 script sets `shared_min_traits <- 2`, while the reconciled manuscript describes recurrent loci in at least five pairs. The exact final script and source version need verification before declaring them equivalent.
3. Original Figure 5 plotting code points to X-drive `DGWAS-5560`, `DGWAS-4096` and `DGWAS-7100` MTAG files. The full depression file is locally available; full sleep/anxiety files were not located. Previously inferred tables are separate from original files and must not silently replace them.
4. Original Figure 5d/e use the original source workbook, not the later corrected workflow. Recovered Figure 5f coloc files include `coloc_result.csv`, `coloc_snp.csv` and `coloc.png` under each of `DGWAS-5560`, `DGWAS-4096` and `DGWAS-7100`. SNP-level data use third-party GWAS sources; keep provider restrictions in view.

## Dependencies and workflow

The historical plotting scripts load various R packages and can install packages or call `rm(list = ls())`; do not source them blindly into an interactive session. Relevant original candidates include `data.table`, `survival`, `readxl`, `ggplot2`, `dplyr`, `tidyr`, `stringr`, `patchwork`, `cowplot`, `scales`, `tibble`, `showtext`, `sysfonts` and `svglite`. The original exact package versions are not established by these script files. Native LDSC, SUPERGNOVA, MTAG, SuSiE/coloc and SMR dependencies and their files remain in their corresponding documented stages; no new model is implied by this inventory.

The scientifically supported high-level flow is: authorized raw data and published summary inputs → original processing and models where a final driver is evidenced → saved historical model outputs → individual figure/table plots → manuscript assembly. Many exact stage-to-stage links remain unresolved, as recorded per artifact. A master runner must not claim to execute unavailable final code or treat input-presence checks as successful analysis.
