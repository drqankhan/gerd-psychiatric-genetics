# Original supplementary source audit

This audit is a source-selection aid, not a declaration that all supplementary results have been reproduced. Both CSV maps are candidates with explicit version/lineage uncertainties. Relative source paths in the maps are relative to the article's `Final article` directory unless an `Initial Draft` prefix is shown, in which case they are relative to the article root.

## Documents and conflicting numbering

- `Final article/Epidemiology and Psychiatric Sciences/Supplementary files/Supplementary_Information.docx` contains an index and captions for 21 supplementary figures. This is a candidate reference; the original artwork and the user's stated manuscript version must determine selection.
- `Final article/Epidemiology and Psychiatric Sciences/Supplementary data Excel.zip` contains 22 separately named workbooks. A local inspection copy was unpacked into `outputs/supp_original_audit/eps_zip` for sheet-name review; the original archive was not modified.
- `Final article/NAture submission/Supplementary_Data_NatureComm_final` contains another 22 numbered workbooks. Despite similar titles, the numbering differs: for example, the GWAS inventory is EPS Data 1 but Nature Data 18; the forward MR estimates are EPS Data 5 but Nature Data 4. All 22 corresponding-number files differ in SHA-256, which does not by itself prove a numerical difference. `supplementary_data_candidate_map.csv` maps by title, not a cell-by-cell comparison.
- The older `NAture submission/Supplementary Data/Supplementary Data Index.xlsx` names a different numbering and labels original Data 20/21 partly templated. Do not copy its numbering into the manuscript without comparison.
- The original MR PDF folder labels forward scatter as Supplementary Fig. 1; the EPS document labels the GWAS inventory as Fig. 1 and forward scatter as Fig. 2. Renaming is not a data issue, and these should not be assumed to have the same numbering.

## Candidate code and execution context

- Supplementary MTAG: `Final article/Figures/Mtag figure/Supp figures/MTAG_supplementary_figures_and_excel_adaptive.R` and `_figures_article_supplementary_manhattan` contain the original plotting code and many per-trait PDF/PNG outputs. The code clears the R environment, conditionally installs packages, hard-codes an unavailable X: drive and searches for files `DGWAS-*_trait_2.txt`. Package discovery, script isolation, version selection and input location must be handled before this code can run safely. Existing PNG/PDF output alone does not establish that the matching full MTAG source file survives.
- Supplementary MR: `Final article/Figures/Bidirectional_MR_Figure/Supplementary_MR_original_PDF_folders/Supplementary_MR_original_PDFs` includes original scatter, leave-one-out, single-SNP and screen outputs. It also contains regenerated output with separate manifests. The exact data and driver used for each legacy panel have not all been established; avoid silently substituting regenerated panels for original versions.
- Mediation supplementary package builder: `Final article/Figures/GUT Figures_fix4_real_exposure_names/Supplementary_Mediation_Output_fix3_fullcsv/supplementary_mediation_package_builder_fix3_fullcsv.R` uses fixed `Initial Draft/Final Article/Mediation analysis` paths and prefers `*_with_indirect_calc.csv` to base CSV inputs when present. Confirm which is consistent with the original submitted results before ordering its execution.
- LDSC, SUPERGNOVA and colocalisation figure scripts and workbook candidates are listed in the figure map. A related script or workbook is not proof of exact source-to-panel lineage.

## Verification boundaries

The manuscript-reconciled MR series and the user's original figure show different counts/effects; identify series before assembling supplementary figures and tables. Archived or final-sounding filenames establish neither analytic validity nor submission status. Do not delete the original workbooks, and do not publish participant-level or FinnGen-derived source data contrary to provider terms.
