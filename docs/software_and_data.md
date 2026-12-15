# Software and data sources

Use compatible, documented versions and record them; the original versions are not all known. These are primary software project links, not a promise that current releases reproduce the historical outputs.

| Purpose | Primary project | Execution |
|---|---|---|
| Two-sample MR | https://github.com/MRCIEU/TwoSampleMR | R package |
| Cox proportional hazards | https://cran.r-project.org/package=survival | R package |
| LD-score regression | https://github.com/bulik/ldsc | Python CLI |
| Local genetic correlation | https://github.com/qlu-lab/SUPERGNOVA | Python CLI |
| Multi-trait analysis | https://github.com/JonJala/mtag | Python CLI |
| Fine-mapping | https://github.com/stephenslab/susieR | R package |
| Colocalisation | https://github.com/chr1swallace/coloc | R package |
| LD processing | https://www.cog-genomics.org/plink/1.9/ | Native CLI |
| SMR/HEIDI | https://yanglab.westlake.edu.cn/software/smr/ | Native CLI and eQTL reference |
| Spreadsheet reading | https://readxl.tidyverse.org/ | R package |
| Large summary tables | https://rdatatable.gitlab.io/data.table/ | R package |

The historical MTAG-derived GERD release is accession GCST90000514: https://www.ebi.ac.uk/gwas/studies/GCST90000514. It already incorporated psychiatric data and is distinct from the ordinary GERD UKB/QSkin data linked from https://doi.org/10.6084/m9.figshare.8986589. Do not silently substitute one for the other. The ordinary data are relevant for sensitivity analyses, not a replacement that reproduces the historical figures.

GTEx data access and attribution: https://gtexportal.org/. UK Biobank access is controlled: https://www.ukbiobank.ac.uk/enable-your-research/apply-for-access. Public summary-statistic downloads may have their own terms and updates; verify phenotype, genome build, ancestry, allele coding, sample sizes and checksums from the data providers before use. GTEx summary statistics alone do not supply a UK Biobank cohort.

For externally installed tools, `source("R/30_external_tools.R")` defines a dry-run-first launcher. It deliberately does not invent the original command, download data, fill missing values or label later-version results as historical. Record exact package/tool versions, checksums and command-line arguments for every actual run.
