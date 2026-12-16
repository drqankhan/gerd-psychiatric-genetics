# Fit a Cox model on an already authorised, prepared cohort. The caller must supply
# the exact historical outcome definition, censoring, exposure and formula; this
# helper does not reconstruct the cohort or claim that a fit matches the article.
fit_cohort_cox <- function(cohort, model_formula) {
  if (!requireNamespace("survival", quietly = TRUE)) stop("Install the survival package.", call. = FALSE)
  if (!is.data.frame(cohort) || !inherits(model_formula, "formula")) stop("Provide a data.frame and an explicit Cox formula.", call. = FALSE)
  missing <- setdiff(all.vars(model_formula), names(cohort))
  if (length(missing)) stop("Missing model variables: ", paste(missing, collapse = ", "), call. = FALSE)
  survival::coxph(model_formula, data = cohort, na.action = stats::na.omit, model = FALSE, x = FALSE, y = FALSE)
}
