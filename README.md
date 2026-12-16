# GERD and psychiatric disorders: original-article code

This repository collects the available R code and small aggregate results for **“Integrative genetic analysis identifies shared loci and directional links between gastroesophageal reflux disease and psychiatric disorders.”** It keeps the original reported series as the reference. The manuscript, patient-level data, full GWAS files and GTEx downloads are not included.

The repository is a **documented historical code collection and partial reproduction**, not a claim that the entire study has been independently reproduced. Some original scripts, exact MTAG covariance settings and full historical sleep/anxiety MTAG outputs have not been recovered; inferred reconstructions are provided and labelled as such. The recovered scripts contain different analysis versions and should not be run as one pipeline.

## What is here

| Study component | Material | Reproduction status |
|---|---|---|
| UK Biobank cohort and Cox models | Original preparation/analysis scripts in `historical/R_source/`; an explicit-formula Cox helper in `R/05_fit_cohort_cox.R` | Historical scripts and cohort definition require reconciliation against the permitted UKB release. The helper does not reconstruct the cohort. |
| Bidirectional MR | Original plotting code and related historical MR libraries; `R/10_historical_mr.R`; reported Figure 3a table and plot | The 18 plotted rows can be replotted. The original figure and the manuscript's retained MR series conflict. All 18 IVW and 584 leave-one-out results match from available preselected instruments and local outcome data. These input extracts are not uploaded. A forward rule inferred from the data and a reverse rule documented in archived code recover all 18 SNP sets. Upstream clumping and the exact drivers remain unverified. |
| Microbial/metabolic mediation | Archived original R code and `R/20_historical_mediation.R` | The helper computes the documented product and delta-method expression from supplied paths; it is not proof that all historical selection steps are recovered. |
| Genome-wide and local genetic correlation | Archived plotting code; 10 selected original global correlations and 11 heritability values; LDSC and SUPERGNOVA are external programs | The selected global and heritability values can be replotted. Exact local-locus membership, commands, inputs and software versions remain to be established. |
| MTAG | Original plotting code, historical depression trait output locally, `R/32_historical_mtag_summary.R`, and `R/35_plot_original_mtag.R` | The available depression output reproduces the original 14 GWAS / 58 MTAG lead-SNP counts under the original plotting rule. Reconstructed full tables match all three reported GWAS/MTAG lead counts and 904 available original locus rows. Full sleep/anxiety files and original covariance settings remain missing; reconstructed tables are inferred, including genome-wide allele-strand assumptions. |
| Fine-mapping and colocalisation | Archived scripts, Figure 5d source rows and three original coloc summaries | Original marker plots and reported regional summaries are recoverable; these are not newly validated credible sets or independent colocalisation analyses. |
| SMR tissue prioritisation | Original Figure 5e aggregate tissue counts | Original cells can be replotted. Full historical SMR input, commands, FDR family and tissue/gene selection require separate verification. |

`docs/historical_code_manifest.csv` maps each archived R file to its local source category and records its SHA-256 hash. Files in `historical/R_source/` are **unaltered historical snapshots**, sometimes drafts or duplicates of different versions. They contain old `X:`, `Z:` and other machine-specific paths, may install packages, change the R environment or write files, and have not been validated as final drivers. Do not source them blindly. New R helpers use a separate configuration file and do not silently replace the original results.

## Important interpretation and version information

- The original depression MTAG used GERD summary statistics from [GCST90000514](https://www.ebi.ac.uk/gwas/studies/GCST90000514), itself derived using MTAG with major depression and other traits. A subsequent GERD–psychiatric MTAG or MR analysis is therefore not independent of that earlier multi-trait input. Sample overlap and effective sample sizes also require review. [Original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9120377/).
- The preserved Figure 3a table has, for example, 61 forward instruments and an exponentiated effect of 1.49 for DGWAS-166. A different retained manuscript table gives 54 instruments and 1.23. They are different result series; do not combine their counts, confidence intervals, diagnostic tests or FDR families. Whether an exponentiated coefficient is an odds ratio depends on the original outcome scale.
- A rule excluding palindromic variants and variants associated with the outcome at P < 1e-5 reproduces the nine original forward SNP lists from the local harmonised data. This is inferred from results, not a recovered driver; outcome-dependent selection can bias inference. The same rule does not recover the nine reverse lists; an outcome-P ≥ 0.01 filter documented in archived code matches all nine reverse sets after legacy strength handling and harmonisation. Both outcome-dependent filters can bias inference.
- Related original MR libraries applied an outcome association filter of P >= 0.01 after harmonisation. This can bias MR inference. `R/10_historical_mr.R` implements it only to examine historical outputs; it does not establish that the exact original driver has been recovered or validate the selection rule.
- An earlier reconstruction derived psychiatric Z scores from rounded P values. Comparing 904 historical locus rows shows the original scores use beta divided by standard error; this particularly affects anxiety. The new reconstruction uses beta/SE, and earlier P-derived results require rerunning before use.
- The original Figure 5 MTAG plotting code excluded three variants with a printed P value of zero. Recomputing those P values from their finite Z scores changes the depression 500-kb lead count from the displayed 58 to 59. `R/32_historical_mtag_summary.R` retains the historical behaviour by default and offers a separately labelled recovery option.
- Figure 5e's original column totals 387, 195 and 95 are sums of counts over 49 tissues, **not counts of distinct genes**. Several panels use different underlying sleep and anxiety dataset identifiers despite similar labels.

These caveats are part of the results record. Keeping the historical values in this repository does not establish that they are publication-ready or independently replicated. See [the reconstruction register](docs/reconstruction_register.md) and [the provenance and input guide](docs/analysis_provenance.md).

## Getting started in RStudio

1. Open `Original_article.Rproj`. Copy `config/paths.example.R` to `config/paths.local.R` and set your paths. The local configuration is ignored by Git. On the original workstation, a local configuration with the supplied C: and Z: paths is already present outside the committed files.
2. Install the necessary R packages from the primary projects listed in [the software guide](docs/software_and_data.md). Do not use packages or data downloaded from unverified mirrors.
3. Run selected scripts from the repository root:

```r
source("R/01_check_original_inputs.R")
check_original_inputs()
source("R/31_plot_original_mr_figure.R")
plot_original_mr()
source("R/33_plot_original_figure5d.R")
plot_original_figure5d()
source("R/36_plot_original_figure5e.R")
plot_original_figure5e()
source("R/37_plot_original_figure4_global.R")
plot_original_global_genetics()
# Local inputs required; all outputs are marked INFERRED and written locally:
source("R/16_check_figure3_input_hashes.R")
check_figure3_input_hashes()
source("R/11_reproduce_original_mr_figure.R")
reproduce_original_figure3a(output_dir = "outputs/my_figure3_check")
source("R/15_audit_reverse_selection.R")
audit_reverse_selection(output_dir = "outputs/my_reverse_selection_check")
source("R/14_reconstruct_original_mtag.R")
reconstruct_original_mtag(output_dir = "outputs/my_inferred_mtag")  # Full files; may take time.
source("R/38_plot_inferred_mtag.R")
plot_inferred_mtag(input_dir = "outputs/my_inferred_mtag",
                   output_dir = "outputs/my_figure5_checks")
source("R/32_historical_mtag_summary.R")
# Only if the original trait output is available:
# summarise_historical_mtag(read_study_config()$original_mtag[["DGWAS-5560"]], "DGWAS-5560")
```

The original Figure 3a, Figure 4 global/heritability, Figure 5d/e and regional colocalisation aggregate tables are in `data/reported/`. These plotted panels can be replotted from the aggregate tables; the full raw or summary-level inputs needed to refit a study are not bundled. The local Windows configuration can also point to the source files in the author's folders. The scripts write into `outputs/`, which is ignored by Git, and refuse to overwrite existing files. Choose fresh output directory names if running the examples again. See the provenance guide for source files located outside the default workstation folders.

Run the small checks using `Rscript tests/test_core.R`. To parse the archived scripts without running them, use `Rscript R/90_check_historical_script_syntax.R`. Parsing does not establish scientific or executable reproducibility.

## Data, privacy and software

UK Biobank participant records, derived individual-level data, genotype files, full GWAS statistics, GTEx eQTL data, local configuration, credentials, manuscripts and generated outputs are excluded. The unaltered historical scripts retain old machine-specific paths, including a Windows username; these paths do not provide access to the files. Access to controlled datasets requires the relevant data holder's permission and must not be bypassed. The repository contains author-generated figure tables including 584 selected leave-one-out rows. The Figure 3 variant-level GWAS input extracts and Figure 5 locus input tables stay local: they contain FinnGen-derived summary statistics, and FinnGen asks users to contact it before hosting its summary statistics online. See [the data guide](docs/software_and_data.md). See `.gitignore` and the software/data guide.

LDSC, MTAG, SUPERGNOVA, PLINK and SMR are not rewritten as R algorithms: the R helper in `R/30_external_tools.R` can launch the separately installed tools with explicitly supplied arguments. Exact commands should only be used after their historical inputs and settings are verified. No software is downloaded or run automatically.

The reference [lung–gut repository](https://github.com/YangZhao-Lab-NJMU/shared-genetics-of-lung-gut-axis) is an example of a published analysis-code repository. This project is independent and does not copy its code. Citation and licensing details should be confirmed by the authors before a formal release.
