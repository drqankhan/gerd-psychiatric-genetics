# Record local software versions without auto-installing or transmitting data.
source("02_Data_Processing/00_config.R")
if (sys.nframe() == 0L) {
  paths <- read_study_config(); p <- file.path(ensure_output_dir(paths), "R_session_info.txt")
  if (file.exists(p)) stop("Output already exists: ", p, call. = FALSE)
  capture.output(sessionInfo(), file = p); message("Wrote ", p)
}
