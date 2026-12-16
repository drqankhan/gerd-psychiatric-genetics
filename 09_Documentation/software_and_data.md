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
| Large summary tables | https://rdatatable.gitlab.io/data.table/ | R package; compressed input also needs `R.utils` |
| Checksum verification | https://cran.r-project.org/package=digest | R package |

The historical MTAG-derived GERD release is accession GCST90000514: https://www.ebi.ac.uk/gwas/studies/GCST90000514. It already incorporated psychiatric data and is distinct from the ordinary GERD UKB/QSkin data linked from https://doi.org/10.6084/m9.figshare.8986589. Do not silently substitute one for the other. The ordinary data are relevant for sensitivity analyses, not a replacement that reproduces the historical figures.

GTEx data access and attribution: https://gtexportal.org/. UK Biobank access is controlled: https://www.ukbiobank.ac.uk/enable-your-research/apply-for-access. Public summary-statistic downloads may have their own terms and updates; verify phenotype, genome build, ancestry, allele coding, sample sizes and checksums from the data providers before use. GTEx summary statistics alone do not supply a UK Biobank cohort.

For externally installed tools, `source("03_Statistical_Analysis/30_external_tools.R")` defines a dry-run-first launcher. It deliberately does not invent the original command, download data, fill missing values or label later-version results as historical. Record exact package/tool versions, checksums and command-line arguments for every actual run.

## Historical Figure 5 input downloads and integrity

`source("02_Data_Processing/04_acquire_mtag_inputs.R")` defines `mtag_source_manifest()` and `acquire_mtag_inputs()`. Nothing is downloaded by sourcing the file. `acquire_mtag_inputs()` checks the five configured paths and compares each file against the SHA-256 recorded from the inputs used for the reconstruction. It reports `verified_existing`, `missing` or `checksum_mismatch`. To explicitly download missing files, call `acquire_mtag_inputs(download = TRUE)`; this can transfer more than 1 GB. Downloads use HTTPS, are checked before being placed at their destination, and never deliberately overwrite an existing file. The `ids` argument limits the requested files.

The manifest lists the exact historical GERD file at the [GWAS Catalog](https://www.ebi.ac.uk/gwas/studies/GCST90000514), [FinnGen R9 sleep summary statistics](https://storage.googleapis.com/finngen-public-data-r9/summary_stats/finngen_R9_SLEEP.gz), and the [MTAG HapMap3 reference](https://github.com/JonJala/mtag). The exact-format DGWAS-5560 and DGWAS-7100 files are DMRdb public mirrors (`www.inbirg.com`), not the original study repositories; identifiers recorded for the underlying sources are ebi-a-GCST005902 and [GCST90225528](https://www.ebi.ac.uk/gwas/studies/GCST90225528), respectively. A download matching the recorded checksum verifies file identity, not phenotype provenance or the validity of the analysis. If a server is unavailable or changes its file, the helper reports an error instead of silently accepting a different release. Consult [FinnGen's access and terms](https://www.finngen.fi/en/access_results) and the other original providers' terms before reuse.

## FinnGen-derived extracts and public hosting

The Figure 3 variant-level inputs and the Figure 5 historical locus tables include FinnGen-derived summary statistics. They remain on the original workstation and are ignored by Git. FinnGen's [R9](https://finngen.gitbook.io/documentation/r9/methods/contact) and [R10](https://finngen.gitbook.io/documentation/r10/methods/contact) documentation asks users wishing to host FinnGen summary statistics on a website to contact FinnGen. Whether each small transformed extract is exempt is not established, so this repository does not host them. An outside researcher needs access to those input files and applicable provider conditions to repeat the checks. The GWAS Catalog [states](https://www.ebi.ac.uk/gwas/docs/faq/) that its summary statistics are CC0 unless a dataset specifies otherwise; this does not establish terms for every non-Catalog source in a mixed table. Cite the original studies and data providers.
