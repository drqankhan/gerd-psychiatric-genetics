# Data and software

The author-supplied manuscript, original figures and supplementary packages are indexed in `sources.csv`. `figures.csv`, `supplement_figures.csv` and `supplement_tables.csv` map supplied figure and table versions to candidate sources. Matching a title does not establish that two supplementary versions contain identical values.

Small reported-value tables are in `data/`. The public repository does not include UK Biobank participant records, full GWAS or GTEx files. FinnGen-derived summary extracts remain local under provider guidance; access and attribution depend on the source. Original UK Biobank data require authorized access.

Copy `config/paths.example.R` to `config/paths.local.R` and edit the paths before running `Run_All.R`. The user's existing local configuration already points to the supplied C: and Z: locations. The script creates a fresh `results/` directory, writes figure redraws and an execution-status report, and does not run unavailable analysis stages. Run `Rscript Run_All.R --plan` to see the workflow.

The figure redraws use base R; the original-style MTAG plot additionally needs `data.table`, `R.utils`, `dplyr`, `ggplot2`, `scales`, `tidyr` and `patchwork`. Other historical analyses use software including TwoSampleMR, LDSC, SUPERGNOVA, MTAG, PLINK, SuSiE, coloc and SMR. Exact historical package versions are not all known. No software is installed automatically by the master script.

Files in `code/original/` are unaltered candidate historical scripts and are not automatically run. Some use obsolete paths or contain package-installation and workspace-clearing commands. They are retained as article-related source material; their status is described in `reproducibility.md`.
