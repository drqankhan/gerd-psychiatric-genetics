# Original analysis provenance and open items

The supplied article has several analysis versions. This guide preserves the original figures and makes clear what can and cannot be reproduced from the files recovered so far. A code archive is not evidence that a specific archived script produced a specific figure.

| Item | Original material | Current evidence and missing details |
|---|---|---|
| Figure 1 overview | Study-flow R script in the historical archive and original diagram | Archived script/diagram need final version mapping; external illustrations may have separate rights. |
| Figure 2 cohort | UKB phenotype/covariate and Cox scripts under `09_Documentation/Historical_R/` | Participant exports are controlled-access. Verify field definitions, censoring dates, code version and covariate transformations; some archived scripts are drafts. No participant-level data in the repository. |
| Figure 3a bidirectional MR | `01_Source_Data/Reported_results/figure3a_original.csv` and original forest script | 18 table rows match the original figure series. Their 9 forward counts/estimates do not match the retained manuscript MR table; 18 IVW rows and 584 leave-one-out rows reproduce with local harmonised files. A rule inferred from the data reproduces all nine forward selected sets; a documented archived filter, strength handling and harmonisation recover all nine reverse selected sets from pre-clumped inputs. Exact original drivers and clumping are missing. Do not mix series. |
| Figure 3b mediation | Original mediation scripts and selected results | Original selected candidates do not define the complete unselected testing family. Related libraries use outcome-P selection. Reconstructed products and direct effects are not proof of causal mediation. |
| Figure 4 genetic correlation | `01_Source_Data/Reported_results/figure4_original_global.csv` and `figure4_original_heritability.csv`; archived Figure 4 plotting scripts | The selected 10 global correlations and 11 heritabilities reproduce the original reported values. Exact local-locus memberships remain unverified. Distinguish observed-scale heritability, genome-wide rg, local covariance/correlation and multiplicity; verify LD scores, partitions, commands and inputs before refitting. |
| Figure 5a–c MTAG | `DGWAS-5560_trait_2.txt` is available on the original workstation; archived original `code.R` | Depression as plotted: 14/58 GWAS/MTAG 500-kb leads, mean chi-squared approximately 1.41/1.65. The inferred GWAS/MTAG lead counts also match 9/46 for sleep and 0/61 for anxiety. All 904 surviving original locus SNPs match in MTAG Z, beta and SE. The full sleep/anxiety historical files, covariance settings, genome-wide SNP sets and exact effective N remain unverified. |
| Figure 5d fine mapping | `01_Source_Data/Reported_results/figure5d_original.csv`, extracted from `Figure6d_6e_source_data.xlsx`, sheet `Plot_Data` | 3 depression `DGWAS-5560` markers on chr6; 8 sleep `DGWAS-120` markers on chr16; 8 anxiety `DGWAS-166` markers on chr6. Original selected markers are not newly validated credible sets. |
| Figure 5e SMR | `01_Source_Data/Reported_results/figure5e_original.csv`, extracted from workbook `Panel_E_Long` | 30 author-generated cells and 387/195/95 sums of 49 tissue-specific counts. A gene may be counted in more than one tissue. GTEx v8 source and exact original filters require provenance. |
| Figure 5f coloc | `01_Source_Data/Reported_results/figure5f_original_summary.csv`, extracted from original `coloc_result.csv` / `coloc_snp.csv` for each trait | Historical PP.H4 0.9804492, 0.9969980, 0.9829512 with 388, 224, 387 variants. These are stored original results, not re-estimated or independent replication. Original datasets/priors and possible sample overlap require review. |

## Historical code boundaries

The 50 distinct R source snapshots, including four clinical candidates, were selected from the supplied original figure/draft directories and the local snapshot of Z-drive code. Duplicate copies are represented by one identical SHA-256 file and multiple rows in `historical_code_manifest.csv`. Two unrelated balding example scripts were excluded. The code can contain machine paths and old workflows; it is provided for audit, not as a verified end-to-end entrypoint.

The historical GERD source was a multi-trait GWAS incorporating major depression, BMI and educational attainment ([source study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9120377/)). This matters when describing downstream psychiatric results and making causal claims. The alternative ordinary-GERD reconstruction is a separate sensitivity and is not substituted into these original result tables.

A previous audit recovered a related historical outcome-P >= 0.01 MR filter and reproduced 21 retained forward IVW rows; it did **not** locate the exact figure-series driver or establish this filter as scientifically valid. Reverse simple-mode/median standard errors were not all reproduced because the original bootstrap seed is unknown. The previous reconstruction computed psychiatric Z from rounded P values; the original historical locus Z matches beta/SE instead. This error is corrected in the new inferred reconstruction; previously generated P-derived outputs need separate reanalysis. Matching original outputs does not establish their scientific validity.

## Next inputs to seek

1. Original sleep and anxiety MTAG trait_1/trait_2 outputs and the original MTAG logs, covariance matrices, SNP/QC rules and input identities.
2. The exact bidirectional-MR figure-series driver and its complete pre-selection, harmonised instrument/result files for each direction.
3. Historical LDSC, SUPERGNOVA, SuSiE/coloc and SMR input manifests, exact commands, parameter values, software versions, reference ancestry/build and output-to-figure mappings.
4. Access-controlled UK Biobank definitions, approved fields and release documentation. Do not upload participant IDs, individual-level outcomes or restricted raw exports to GitHub.

The user may retain historical outputs as historical results. They should be labelled consistently and their limitations considered before a publication asserts independent replication or causality.

## Inferred MTAG reconstruction, December 2026

`09_Documentation/Prior_audits/12_recover_original_mtag_weights.R` fits a two-input linear model using the original locus summary data; deterministic held-out SNPs from the same locus reproduce its Z scores, but linked SNPs do not constitute independent validation. `09_Documentation/Prior_audits/14_reconstruct_original_mtag.R` applies those weights to checksum-verified GWAS inputs, matching on rsID with the historical GERD/HapMap3 intersection. The SNP membership rule exactly recovers the available 1,011,391-variant depression file; its application to sleep/anxiety is an inference. The 904 SNP-level locus rows are local only; they preserve summary statistics, including the original trait Z and MTAG estimates, and contain no individual-level records.

The full run yielded 14→58, 9→46 and 0→61 plotted GWAS→MTAG 500-kb lead counts, respectively, and original rounded mean chi-squared values. Across the 243, 445 and 216 original locus rows, maximum Z differences were at most 4.1e-14. The complete historical sleep/anxiety files and covariance matrices remain absent, so genome-wide equality, sample overlap assumptions and effective sample sizes are not proven. Genome-wide allele-strand alignment, especially for palindromic variants, is an additional assumption for sleep/anxiety; the original-locus checks do not establish it for every variant. The original source frequency is retained alongside an explicitly allele-aligned frequency; the historical frequency can correspond to the other allele. Numerical P values of zero are excluded for historical plotting, and a separate stable P value is retained.

The forward-MR selection rule is a post-hoc hypothesis matching the nine archived sets from the available preselected and harmonised instruments. It does not reconstruct upstream instrument clumping or prove the old code used that precise rule. Applied to the reverse inputs, it failed for all nine sets. The reverse refit instead uses the outcome-P ≥ 0.01 rule in archived script 043_helan_buchong.R, following the archived legacy strength formula (which uses the first variant’s sample size for the whole exposure) and harmonisation; this independently matches the nine archived reverse lists. The exact historical driver and upstream clumping are still not recovered. The additional outcome-P filter is outcome-dependent and can bias MR estimates. The earlier retained series and original figure series must remain separate.

## Using different source-file locations

In a fresh clone, copy `config/paths.example.R` to `config/paths.local.R` and set `article_root`, `output_root` and other required fields. Set `original_coloc_root` to the author-supplied historical locus files. The 904 original locus rows and full input files are not included in the repository because the locus tables contain FinnGen-derived summary statistics. Supply their actual paths explicitly, preserving the named IDs and verifying checksums:

```r
source("09_Documentation/Prior_audits/14_reconstruct_original_mtag.R")
paths <- read_study_config()
psychiatric <- c(`DGWAS-5560` = "D:/study/DGWAS-5560.gz",
                 `DGWAS-4096` = "D:/study/finngen_R9_SLEEP.gz",
                 `DGWAS-7100` = "D:/study/DGWAS-7100.gz")
reconstruct_original_mtag(paths = paths, source_files = psychiatric,
  historical_gerd = "D:/study/GCST90000514_buildGRCh37.tsv.gz",
  hm3_file = "D:/study/w_hm3.snplist", output_dir = "outputs/my_mtag_run")
```

Use actual paths rather than the examples above. Full-source reconstruction checks the recorded source hashes by default and refuses to overwrite results. The Figure 3 refit also needs the local harmonised and pre-clumped files. Place them in `01_Source_Data/Local_restricted/mr_figure3/forward`, `01_Source_Data/Local_restricted/mr_figure3/reverse` and `01_Source_Data/Local_restricted/mr_figure3/GERD_historical_MTAG_union_outcome.csv`; on the original workstation these have been prepared locally. Alternatively pass `forward_dir` and `reverse_input_dir` to the refit, or `input_dir` to the reverse audit. `09_Documentation/Prior_audits/16_check_figure3_input_hashes.R` checks the local extracts against `01_Source_Data/Reported_results/figure3_input_sha256.csv`. The small reported leave-one-out table alone cannot supply their association statistics.
