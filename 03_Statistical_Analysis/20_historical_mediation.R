# Transparent reconstruction of the historical three-path product calculation.
# Inputs must be IVW rows with explicit exposure and outcome IDs; no source files
# or selected chains are inferred. Output does not establish a causal mechanism.
historical_mediation <- function(path_a, path_b, path_c, same_direction_only = TRUE) {
  required <- c("id.exposure", "id.outcome", "b", "se")
  for (x in list(path_a, path_b, path_c)) if (!is.data.frame(x) || !all(required %in% names(x))) stop("Each path needs id.exposure, id.outcome, b and se.", call. = FALSE)
  prep <- function(x, tag) {
    out <- x[, required, drop = FALSE]
    if (anyDuplicated(out[c("id.exposure", "id.outcome")])) stop("Duplicate IDs in path ", tag, "; select a unique IVW row before joining.", call. = FALSE)
    if (!is.numeric(out$b) || !is.numeric(out$se) || any(!is.finite(out$b)) || any(!is.finite(out$se) | out$se < 0)) stop("Invalid beta or SE in path ", tag, call. = FALSE)
    names(out) <- c("exposure", "outcome", paste0("b_", tag), paste0("se_", tag)); out
  }
  a <- prep(path_a, "a"); b <- prep(path_b, "b"); c <- prep(path_c, "c")
  names(a)[1:2] <- c("X", "M"); names(b)[1:2] <- c("M", "Y"); names(c)[1:2] <- c("X", "Y")
  x <- merge(merge(a, b, by = "M"), c, by = c("X", "Y"))
  x$indirect <- x$b_a * x$b_b
  if (same_direction_only) x <- x[sign(x$indirect) == sign(x$b_c), , drop = FALSE]
  x$direct_descriptive <- x$b_c - x$indirect
  x$proportion_descriptive <- ifelse(x$b_c == 0, NA_real_, x$indirect / x$b_c)
  x$se_indirect <- sqrt(x$b_b^2 * x$se_a^2 + x$b_a^2 * x$se_b^2)
  x$p_indirect <- ifelse(x$se_indirect > 0, 2 * pnorm(-abs(x$indirect / x$se_indirect)), NA_real_)
  x
}
