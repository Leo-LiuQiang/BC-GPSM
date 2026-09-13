args <- commandArgs(TRUE)
arg <- function(key, default = NULL) {z <- args[startsWith(args, paste0(key, "="))]; if(length(z)) sub(paste0(key, "="), "", tail(z, 1L), fixed = TRUE) else default}
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))
required <- c("input", "output", "library", "mode")
if(any(vapply(required, function(k) is.null(arg(k)), logical(1)))) stop("Supply input=..., output=..., library=..., mode=reviewer|full explicitly.")
scripts <- arg("scripts", dirname(script)); source(file.path(scripts, "application_suite.R"))
rr_application_suite(input_root = arg("input"), output_root = arg("output"), library_dir = arg("library"),
  scripts = scripts, mode = arg("mode"), raw_path = arg("raw"))
