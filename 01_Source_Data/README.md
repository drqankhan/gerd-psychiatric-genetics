# Source data

`Reported_results/` contains the small original reported tables used for verified replotting. Paths for original local files are set in `config/paths.local.R`, which is not uploaded. The ignored `Local_restricted/` folder contains local-only derived extracts; never upload UK Biobank participant records, restricted data or provider-derived data without permission.

The 19 Figure 3 local extracts can be checked against `Reported_results/figure3_input_sha256.csv`. Original full MTAG, phenotype and LD files are separate. See [`software_and_data.md`](../09_Documentation/software_and_data.md) and [`main_artifact_mapping.csv`](../09_Documentation/main_artifact_mapping.csv).

Copies of the identified Table 1, Figure 2 and Figure 5d/e aggregate workbooks are locally staged in ignored `Local_restricted/original_aggregates/`. Their original source paths and checksums are recorded in `09_Documentation/reference_file_manifest.csv`.
