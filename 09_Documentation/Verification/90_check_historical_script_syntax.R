# Syntax-only audit of archived historical files: does not source or execute them.
source("02_Data_Processing/00_config.R")
check_archived_R_syntax <- function(paths = read_study_config()) {
  files <- sort(list.files("09_Documentation/Historical_R", pattern = "[.]R$", full.names = TRUE))
  if (!length(files)) stop("No archived R source files found.", call. = FALSE)
  records <- lapply(files, function(f) {
    error <- NULL
    tryCatch(parse(file = f, encoding = "UTF-8"), error = function(e) error <<- conditionMessage(e))
    data.frame(file = f, syntax = if (is.null(error)) "PARSES" else "PARSE_ERROR", message = if (is.null(error)) "" else error, stringsAsFactors = FALSE)
  })
  do.call(rbind, records)
}
if (sys.nframe() == 0L) {paths <- read_study_config(); x <- check_archived_R_syntax(paths); p <- file.path(ensure_output_dir(paths), "historical_R_syntax_only.csv"); if (file.exists(p)) stop("Output already exists: ", p, call. = FALSE); write.csv(x, p, row.names = FALSE); print(table(x$syntax)); cat("Syntax parsing does not establish that the scripts run or reproduce the original analysis.\n")}
