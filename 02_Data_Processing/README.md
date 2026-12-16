# Data preparation

Scripts check configured paths, extract the reported source tables and optionally obtain checksum-matched public inputs. They do not reconstruct an unavailable final participant-level cohort driver. `00_config.R` reads the ignored `config/paths.local.R`; use `config/paths.example.R` as a template. No package is installed or dataset downloaded automatically.
