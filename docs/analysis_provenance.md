# Original analysis provenance and open items

The supplied article has several analysis versions. This guide preserves the original figures and makes clear what can and cannot be reproduced from the files recovered so far. A code archive is not evidence that a specific archived script produced a specific figure.

| Item | Original material | Current evidence and missing details |
|---|---|---|
| Figure 1 overview | Study-flow R script in the historical archive and original diagram | Archived script/diagram need final version mapping; external illustrations may have separate rights. |
| Figure 2 cohort | UKB phenotype/covariate and Cox scripts under `historical/R_source/` | Participant exports are controlled-access. Verify field definitions, censoring dates, code version and covariate transformations; some archived scripts are drafts. No participant-level data in the repository. |
| Figure 3a bidirectional MR | `data/reported/figure3a_original.csv` and original forest script | 18 table rows match the original figure series. Their 9 forward counts/estimates do not match the retained manuscript MR table; figure-series harmonised SNP input trees and exact original driver remain unresolved. Do not mix series. |
| Figure 3b mediation | Original mediation scripts and selected results | Original selected candidates do not define the complete unselected testing family. Related libraries use outcome-P selection. Reconstructed products and direct effects are not proof of causal mediation. |
| Figure 4 genetic correlation | `data/reported/figure4_original_global.csv` and `figure4_original_heritability.csv`; archived Figure 4 plotting scripts | The selected 10 global correlations and 11 heritabilities reproduce the original reported values. Exact local-locus memberships remain unverified. Distinguish observed-scale heritability, genome-wide rg, local covariance/correlation and multiplicity; verify LD scores, partitions, commands and inputs before refitting. |
| Figure 5a–c MTAG | `DGWAS-5560_trait_2.txt` is available on the original workstation; archived original `code.R` | Depression as plotted: 14/58 GWAS/MTAG 500-kb leads, mean chi-squared approximately 1.41/1.65. Sleep `DGWAS-4096_trait_2.txt`, anxiety `DGWAS-7100_trait_2.txt`, historical covariance settings and exact per-variant effective N remain unverified. |
| Figure 5d fine mapping | `data/reported/figure5d_original.csv`, extracted from `Figure6d_6e_source_data.xlsx`, sheet `Plot_Data` | 3 depression `DGWAS-5560` markers on chr6; 8 sleep `DGWAS-120` markers on chr16; 8 anxiety `DGWAS-166` markers on chr6. Original selected markers are not newly validated credible sets. |
| Figure 5e SMR | `data/reported/figure5e_original.csv`, extracted from workbook `Panel_E_Long` | 30 author-generated cells and 387/195/95 sums of 49 tissue-specific counts. A gene may be counted in more than one tissue. GTEx v8 source and exact original filters require provenance. |
| Figure 5f coloc | `data/reported/figure5f_original_summary.csv`, extracted from original `coloc_result.csv` / `coloc_snp.csv` for each trait | Historical PP.H4 0.9804492, 0.9969980, 0.9829512 with 388, 224, 387 variants. These are stored original results, not re-estimated or independent replication. Original datasets/priors and possible sample overlap require review. |

## Historical code boundaries

The 46 distinct R source snapshots were selected from the supplied original figure/draft directories and the local snapshot of Z-drive code. Duplicate copies are represented by one identical SHA-256 file and multiple rows in `historical_code_manifest.csv`. Two unrelated balding example scripts were excluded. The code can contain machine paths and old workflows; it is provided for audit, not as a verified end-to-end entrypoint.

The historical GERD source was a multi-trait GWAS incorporating major depression, BMI and educational attainment ([source study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9120377/)). This matters when describing downstream psychiatric results and making causal claims. The alternative ordinary-GERD reconstruction is a separate sensitivity and is not substituted into these original result tables.

A previous audit recovered a related historical outcome-P >= 0.01 MR filter and reproduced 21 retained forward IVW rows; it did **not** locate the exact figure-series driver or establish this filter as scientifically valid. Reverse simple-mode/median standard errors were not all reproduced because the original bootstrap seed is unknown. A larger original/reconstructed discrepancy is documented for MTAG; it is not safe to describe all differences as rounding.

## Next inputs to seek

1. Original sleep and anxiety MTAG trait_1/trait_2 outputs and the original MTAG logs, covariance matrices, SNP/QC rules and input identities.
2. The exact bidirectional-MR figure-series driver and its complete pre-selection, harmonised instrument/result files for each direction.
3. Historical LDSC, SUPERGNOVA, SuSiE/coloc and SMR input manifests, exact commands, parameter values, software versions, reference ancestry/build and output-to-figure mappings.
4. Access-controlled UK Biobank definitions, approved fields and release documentation. Do not upload participant IDs, individual-level outcomes or restricted raw exports to GitHub.

The user may retain historical outputs as historical results. They should be labelled consistently and their limitations considered before a publication asserts independent replication or causality.
