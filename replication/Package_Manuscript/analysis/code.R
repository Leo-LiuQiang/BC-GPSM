# Single entry point for installed, pinned-package manuscript replication.
# Rscript analysis/code.R mode=short|full output_root=/new/path workers=4
stage_c_driver_file <- function() {
  sourced <- vapply(sys.frames(), function(frame) if (is.null(frame$ofile)) NA_character_ else as.character(frame$ofile), character(1))
  sourced <- sourced[!is.na(sourced)]
  if (length(sourced)) return(normalizePath(tail(sourced, 1L), mustWork = TRUE))
  argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!length(argument)) stop("Source analysis/code.R or execute it as an R script.")
  normalizePath(sub("^--file=", "", argument[1L]), mustWork = TRUE)
}
options(stage_c.analysis_dir = dirname(stage_c_driver_file()))
source(file.path(getOption("stage_c.analysis_dir"), "R", "stage_c_support.R"))
source(file.path(getOption("stage_c.analysis_dir"), "R", "stage_c_verify.R"))

stage_c_replicate <- function(mode = "short", output_root = NULL, workers = 4L,
                              components = c("main", "higher_arm", "applications", "example", "km", "design", "scaling"),
                              presentation = TRUE, record_examples = FALSE) {
  started <- proc.time()[["elapsed"]]
  if (length(workers) != 1L || is.na(workers) || !workers %in% 1:4) stop("workers must be 1 through 4.")
  candidate <- if (is.null(output_root)) file.path(sc_analysis_dir(), "output", "stage_C_20260908", mode) else output_root
  previous_outputs <- file.path(candidate, "output_manifest.csv")
  if (file.exists(previous_outputs)) {
    stage_c_verify_files(utils::read.csv(previous_outputs, stringsAsFactors = FALSE), normalizePath(candidate))
  }
  ctx <- sc_context(mode, output_root)
  all_components <- c("main", "higher_arm", "applications", "example", "km", "design", "scaling")
  if (any(!components %in% all_components)) stop("Unknown requested component.")
  run <- function(name, script, arguments = character()) {
    if (stage_c_verify_component(ctx$root, name, ctx$project)) {
      message("Verified completed component: ", name)
      return(invisible(TRUE))
    }
    binary <- file.path(R.home("bin"), "exec", "R")
    if (!file.exists(binary)) binary <- file.path(R.home("bin"), "R")
    args <- c(paste0("mode=", mode), paste0("output_root=", ctx$root), arguments)
    status <- system2(binary, c("--no-echo", "--no-restore", shQuote(paste0("--file=", file.path(ctx$analysis, "R", script))),
                               "--args", shQuote(args)), env = paste0("R_HOME=", shQuote(R.home())))
    if (status != 0L) stop("Component ", name, " failed with status ", status)
    stopifnot(stage_c_verify_component(ctx$root, name, ctx$project))
  }
  if ("main" %in% components) run("main_simulation", "stage_c_simulations.R", c("study=main", paste0("workers=", workers)))
  if ("higher_arm" %in% components) run("higher_arm", "stage_c_higher_worker.R")
  if ("applications" %in% components) for (dataset in c("actg175", "project_star")) {
    run(file.path("applications", dataset), "stage_c_applications.R", paste0("dataset=", dataset))
  }
  for (phase in intersect(c("example", "km", "design", "scaling"), components)) {
    run(file.path("auxiliary", phase), "stage_c_auxiliary.R", paste0("phase=", phase))
  }
  if (!setequal(components, all_components)) {
    message("Selected components completed. A complete replication requires all components and presentation.")
    return(invisible(ctx$root))
  }
  stage_c_verify(ctx$root, require_presentation = FALSE, check_output_manifest = FALSE)
  presentation_file <- file.path(ctx$analysis, "stage_c_presentation.R")
  if (presentation) {
    if (!file.exists(presentation_file)) stop("Missing master presentation script: ", presentation_file)
    options(bcgpsm.analysis_dir = ctx$analysis)
    source(presentation_file)
    stage_c_presentation(ctx$root, mode)
  }
  if (record_examples) {
    if (!requireNamespace("jsonlite", quietly = TRUE) || as.character(utils::packageVersion("jsonlite")) != "2.0.0") {
      stop("Optional printed-example recording requires locked jsonlite 2.0.0.")
    }
    dir.create(file.path(ctx$root, "printed_examples"), showWarnings = FALSE)
    utils::write.csv(data.frame(package = "jsonlite", version = "2.0.0"),
                     file.path(ctx$root, "printed_examples", "dependency_manifest.csv"), row.names = FALSE)
    binary <- file.path(R.home("bin"), "exec", "R")
    if (!file.exists(binary)) binary <- file.path(R.home("bin"), "R")
    arguments <- c(paste0("library_dir=", ctx$library), paste0("output_dir=", file.path(ctx$root, "printed_examples")))
    status <- system2(binary, c("--no-echo", "--no-restore", shQuote(paste0("--file=", file.path(ctx$analysis, "stage_c_check_examples.R"))),
                               "--args", shQuote(arguments)), env = paste0("R_HOME=", shQuote(R.home())))
    if (status != 0L) stop("Printed manuscript examples failed verification.")
  }
  source_paths <- c(file.path(ctx$analysis, "code.R"), file.path(ctx$analysis, "R", "stage_c_verify.R"),
                    file.path(ctx$analysis, "R", "stage_c_higher_worker.R"),
                    if (presentation) list.files(ctx$analysis, pattern = "^stage_c_.*(presentation|claims)[.]R$", full.names = TRUE) else character(),
                    if (presentation) list.files(file.path(ctx$analysis, "..", "GPSM_Package"),
                      pattern = "[.]tex$|^drgpsm[.]bib$", full.names = TRUE) else character(),
                    if (record_examples) c(file.path(ctx$analysis, "stage_c_check_examples.R"),
                      file.path(ctx$analysis, "..", "GPSM_Package", c("sec_interface.tex", "sec_illustrations.tex"))) else character())
  manifests <- list.files(ctx$root, "stage_c_manifest[.]rds$", recursive = TRUE, full.names = TRUE)
  for (path in manifests) source_paths <- c(source_paths, file.path(ctx$project, readRDS(path)$sources$path))
  utils::write.csv(sc_files(source_paths, ctx$project), file.path(ctx$root, "source_manifest.csv"), row.names = FALSE)
  complete <- list(mode = mode, numerical_complete = TRUE, presentation_complete = presentation,
                   signature = ctx$manifest$signature, last_invocation_seconds = proc.time()[["elapsed"]] - started,
                   completed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
  sc_atomic_rds(complete, file.path(ctx$root, "completion.rds"))
  writeLines(c(paste0("mode=", mode), "numerical_complete=TRUE", paste0("presentation_complete=", presentation),
               paste0("last_invocation_seconds=", complete$last_invocation_seconds),
               "short_mode_is_execution_demonstration_only=TRUE"), file.path(ctx$root, "completion.txt"))
  files <- list.files(ctx$root, recursive = TRUE, full.names = TRUE)
  files <- files[basename(files) != "output_manifest.csv"]
  utils::write.csv(sc_files(files, ctx$root), file.path(ctx$root, "output_manifest.csv"), row.names = FALSE)
  stage_c_verify(ctx$root, require_presentation = presentation, check_output_manifest = TRUE)
  message("Verified ", mode, " replication complete: ", ctx$root)
  invisible(ctx$root)
}

if (!isTRUE(getOption("stage_c.no_autorun"))) {
  requested <- strsplit(sc_arg("components", "main,higher_arm,applications,example,km,design,scaling"), ",", fixed = TRUE)[[1L]]
  stage_c_replicate(sc_arg("mode", "short"), sc_arg("output_root"), as.integer(sc_arg("workers", "4")), requested,
                    presentation = !tolower(sc_arg("presentation", "true")) %in% c("false", "0", "no"),
                    record_examples = tolower(sc_arg("record_examples", "false")) %in% c("true", "1", "yes"))
}
