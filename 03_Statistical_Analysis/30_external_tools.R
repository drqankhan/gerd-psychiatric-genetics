# Most genetic programs used by the article are native Python/C++ tools.
# This R helper prints an explicitly supplied command; execution is opt-in.
# Prepare tool-specific arguments from documented historical records first.
run_external_tool <- function(executable, args, execute = FALSE, stdout_file = "", stderr_file = "") {
  if (length(executable) != 1L || !file.exists(executable)) stop("Executable not found: ", executable, call. = FALSE)
  if (!is.character(args) || anyNA(args)) stop("args must be a character vector without missing values.", call. = FALSE)
  if (!is.logical(execute) || length(execute) != 1L || is.na(execute)) stop("execute must be TRUE or FALSE.", call. = FALSE)
  command <- paste(c(shQuote(executable), shQuote(args)), collapse = " ")
  if (!execute) { cat("DRY RUN: ", command, "\n", sep = ""); return(invisible(command)) }
  status <- system2(executable, args = shQuote(args), stdout = stdout_file, stderr = stderr_file)
  if (!identical(as.integer(status), 0L)) stop("External tool failed with status ", status, call. = FALSE)
  invisible(status)
}
