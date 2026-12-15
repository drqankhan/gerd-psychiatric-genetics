# Local checks

Checks performed 15 December 2026 on Windows R 4.5.2 (ucrt), data.table 1.18.0, readxl 1.4.5, TwoSampleMR 0.6.29 and survival 3.8.3. These are the versions used for these checks, not a claim that the historical study used them.

- `tests/test_core.R`: outcome-P selection boundaries, mediation product and delta-method arithmetic, 500-kb lead pruning, and aggregate table dimensions/identities.
- `tests/test_against_local_sources.R`: all six small reported tables re-extracted from and compared with the supplied original figure/source files; available depression MTAG output gives the original 14 GWAS / 58 MTAG lead counts with the historical P > 0 plotting filter, and 59 MTAG leads when the three zero-P values are recovered from Z.
- `tests/test_retained_mr_local.R`: 21 IVW counts, betas, SEs and P values matched the *retained manuscript table series* using the related historical outcome-P filter and the separately prepared local harmonised files. This is not a reproduction of the conflicting original Figure 3a series and does not validate instrument selection or causal assumptions.
- All 46 archived historical R files parsed without syntax errors. Parsing does not execute them or show that their old paths, assumptions or model versions are correct.
- Figure 3a, Figure 4 global/heritability, Figure 5d and Figure 5e plotting scripts ran with only the included aggregate data and example paths; outputs are ignored by Git. Figure 5a depression ran against the local historical MTAG output.

These checks do not reproduce the individual-level cohort, original bidirectional figure-series instruments, full MTAG family, original local correlation analysis, fine-mapping, colocalisation or 49-tissue SMR workflow. Those remain subject to the missing source files, exact settings and scientific interpretation issues in `analysis_provenance.md`.
